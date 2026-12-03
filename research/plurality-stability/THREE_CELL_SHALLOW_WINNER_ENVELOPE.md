# Shallow transfer envelopes for nearby balanced score winners

Let \(A\) be an ordinary balanced planar partition that wins for
the adjusted scores \(T_r1_{A_i}-\beta_i\), and align \(T\) by its
centroid matrix as in (B12). Write \(D=\gamma_2(A\ne T)\).
Under the indicated bounds on \(D\), every inward transfer depth
in \(B_R\) is at most the directed cap below.

| Rate band | \(D\) upper limit | \(R\) | Directed depth upper bound |
|---|---:|---:|---:|
| \([0.90,0.91]\) | \(10^{-42}\) | \(19\) | \(0.00499\) |
| \([0.91,0.95]\) | \(10^{-98}\) | \(31\) | \(0.00209\) |

Both caps lie within the shallow-transfer comparison (STP1).
Consequently a balanced score winner within these mismatch
ranges with \(S_r(A)\ge S_r(T)\) is the aligned simplex.
The argument uses the actual Gaussian kernel at all radii in
the induction and retains the signs of the three label transfers.
[Shallow core comparison](THREE_CELL_SHALLOW_TRANSFER_RIGIDITY.md)

## Initial score estimates

Fix a correlation slab \([a,b]\) and define
\(\sigma_a=\sqrt{1-a^2}\), \(\sigma_b=\sqrt{1-b^2}\),
where the actual standard deviation is \(\sigma=\sqrt{1-r^2}\).
Let \(D_0\) be the stated mismatch upper limit. Use \(P=16\) in
the first band and \(P=26\) in the second, so each actual price
contrast is bounded in absolute value by \(P D_0\) by (BW2).
In the pair coordinates \((z,t)\) for a transfer \(i\to j\),
the depth \(t\) is positive and \(z\ge-t/\sqrt3\). Write
\(C=(1_{A_j}-1_{T_j})-(1_{A_i}-1_{T_i})\).
The winner inequality bounds the reference pair gap \(U_{ij}\)
above by \(\beta_i-\beta_j+T_r C\).
By (BW1) and the score floor \(0.8\min(t,h)\) from (DT1),
\[
  0.8\min(t,h)
       \le D_0\left(P+\frac{\exp(|x|^2/2)}{1-b^2}\right),         \tag{SWE1}
\]
where \(h=0.005\) or \(0.0021\) according to the band. The floor
follows by checking it at \(h\) and using concavity up to that
depth. When the right side is below \(0.8h\), it gives a depth
bound directly. In particular it gives the initial cap on \(B_{10}\).
[Balance and exact score bounds](THREE_CELL_BALANCED_WINNER_DEPTH.md)
· [Saturated reference gap](THREE_CELL_LAYERED_TRANSFER_BASIN.md)

## Induction across radial shells

Suppose all previous transfers in \(B_R\), \(R\ge10\), have depth
bounded by a nondecreasing function \(w\) of radius, whose
values are below \(h\). Extend \(w\) as a constant beyond \(R\).
Consider an observation point in the next shell \(R\le |x|\le
R+\delta\). Let \(p_R\) be an upper bound on the conditional
source mass outside \(B_R\). It is bounded by the mass outside
this ball for a Gaussian with mean length \(b(R+\delta)\)
and standard deviation \(\sigma_a\). The radial Gaussian
probability of an exterior set increases with the length of
the mean, by conditioning in the perpendicular coordinate.
Increasing the standard deviation then increases the
exterior probability because the enlarged mean is inside
\(B_R\) and each noise ray can leave the ball only once.
After rescaling by \(R\), the mean length \(b+b\delta/R\)
and standard deviation \(\sigma_a/R\) decrease with \(R\).
Thus the same upper bound decreases as \(R\) increases.
The checker integrates the two conditional radial Gaussian tails
by their upper endpoints on 128 transverse panels in \([0,6]\),
and adds the full two-sided omitted transverse tail.
[Conditional exterior mass calculation](THREE_CELL_SIGNED_EXTERIOR_SUPPORT_TRACE.md#es1-exterior-conditional-mass-and-tangential-derivative-moment)

A transfer in this shell must have \(t<1/4\). For \(1/4\le
t\le3/2\), the cone gives \(z\ge\sqrt{100-(3/2)^2}\).
Restricting the reflected score integral to the quadrant gives
\(U_{ij}\ge\Phi(rz/\sigma)(2\Phi(rt/\sigma)-1)>0.3\).
For \(t>3/2\), the two halfspace conditions on \(T_i\) and
the opposite halfspace for \(T_j\) give
\(U_{ij}\ge1/2-2\overline\Phi(rt/\sigma)>0.3\).
Meanwhile the previous source lies in the three full strips
of half-width \(h\). The winner inequality gives an upper
bound \(P D_0+12h\phi(0)/\sigma_b+2p_R<0.3\) for the gap.
The numerical comparisons are uniform using \(p_{10}\).

For the remaining \(t<1/4\), put \(z_R=\sqrt{R^2-1/16}\), so
\(z\ge z_R\). The positive previous sources for \(C\) have types
\(i\to j\), \(i\to k\), \(k\to j\), with coefficients \(2,1,1\).
The last two types lie within depth \(h\) of the other reference
rays. Their projection onto the current tangent axis is at most
\(2h/\sqrt3\). Indeed the other ray makes angle \(120^\circ\)
with this axis and has tangential coordinate at least
\(-h/\sqrt3\), and its normal displacement contributes at most
\(\sqrt3 h/2\). Thus the combined contribution of these two types
is at most \(2\overline\Phi((a z_R-2h/\sqrt3)/\sigma_a)\).

For the same-pair source \(i\to j\), write \(Y_z,Y_t\) for the
conditional tangent and normal coordinates of a draw from the
kernel at \(x\). They are independent with means \(rz,rt\)
and common standard deviation \(\sigma\). On the preceding
same-pair source, the cone and the depth cap give
\(|Y|\le\max(Y_z,0)+2h\). Its conditional mass is at most
\[
             \frac{\phi(0)}{\sigma}
                    \mathbb E\, w(\max(Y_z,0)+2h),
\]
by integrating the normal density over depth
\(0\le Y_t\le w(\max(Y_z,0)+2h)\).
For a proposed upper depth \(v\le h\), any transfer at \(t\ge v\)
has normalized reference gap at least
\[
 \frac{\sigma}{2\phi(0)}U_{ij}
 \ \ge\ r v\,\Phi(r z_R/\sigma)
                  \exp(-r^2h^2/(2\sigma^2))>(a-10^{-4})v,
\]
by the same quadrant comparison and a lower bound on the normal
density between zero and \(rv/\sigma\). Hence it suffices to
dominate the following recursion, together with the pointwise
bound (SWE1) when that gives a smaller valid cap:
\[
 v\ \ge\
 \frac{\mathbb E\, w(\max(Y_z,0)+2h)
       +\frac{\sigma_a}{\phi(0)}
            [p_R+\overline\Phi((a z_R-2h/\sqrt3)/\sigma_a)]
       +\frac{\sigma_a}{2\phi(0)}P D_0}{a-10^{-4}} .             \tag{SWE2}
\]
The term \(p_R\) charges all unknown outward sources with the
largest possible contrast. Previous sources use the actual
same-label and cross-label geometry.

For a nondecreasing shell envelope \(w\), the expectation in
(SWE2) is the initial width plus each prior increase times a
one-dimensional Gaussian upper tail at the corresponding
radius minus \(2h\). The mean is at most \(b(R+\delta)\).
At this mean the appropriate upper variance is \(\sigma_a^2\)
for a threshold above the mean, and \(\sigma_b^2\) otherwise.
Every threshold is positive, so applying \(\max(Y_z,0)\)
does not change these tail events. This gives a directed upper
bound for all allowed observations, including those on the
two shell boundaries.

The replay uses correlation slabs of width \(1/1000\) and
radial shells of width \(1/40\) on the first band. On the second
band it uses widths \(1/500\) and \(1/20\), respectively.
Each new bound is rounded up to a multiple of \(10^{-17}\)
and made nondecreasing by taking its maximum with the previous
cap. The entire sequence stays below the chosen shallow
depth on each band. The analytic implication of each bound
is pointwise for transfers at which the winner inequality holds,
so the induction gives the depth cap up to null sets.

The comparison applies to the near-simplex branch at the stated
mismatch levels. The source constraints for greater mismatch,
and the finite joint core comparison for distant partitions,
remain open parts of the global problem.
[First thick-transfer source constraints](THREE_CELL_FIRST_DEPTH_CORRIDOR.md)
· [Directed shell replay](check_three_cell_shallow_winner_envelope.py)

~~~sh
.venv/bin/python research/plurality-stability/check_three_cell_shallow_winner_envelope.py
~~~
