# A compact mixing test using the original Gaussian two-step bound

Let \(A\) be a balanced planar Gaussian three-cell maximizer,
\(.902\le r<1\), \(h=\sqrt{1-r^2}\), \(\lambda=h/r\),
\(v=(1,1,1)/3\), and \(\beta\) the centered winner prices.
Write
\[
 H_s(x)_i=\Pr(A(rx+sZ)=i),\quad F=H_h,\quad b=v+\beta,
 \qquad S=\sqrt{8/5},\quad R=.14 .
\]
All positions are **receiver** positions. For independent standard
planar Gaussians \(X,Z\), put \(w(x)\) equal to the expected
triangle slack in the discrete metric for the three labels at
\(rx-hZ,x,rx+hZ\), in that order. Use the hypothesis
\[
 W_A=\mathbb E w(X)\le W_T,\qquad
 W_T=2N_T(\arccos r)-N_T(2\arccos r),                         \tag{R}
\]
where \(N_T\) is the angular disagreement of the simplex.
[RR8–RR12](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
supply (R) for a single minimum-ratio witness to any failure,
including an equality-only failure. Maximality at one prescribed
rate alone does not supply (R).

## Results

**RT1.** On the closed disk of radius \(R\), under (R),
\[
\begin{array}{ll}
 F(x)\in [v,b]+[-10^{-9},10^{-9}]^3
 &\Longrightarrow\
 \displaystyle\min_{|u|=1}\|\lambda DF(x)u\|_\infty>1/3000,\\[2mm]
 h\le s\le Sh,\quad H_s(x)=v
 &\Longrightarrow\
 \displaystyle\min_{|u|=1}\|(s/r)DH_s(x)u\|_\infty>.01 .
\end{array}
\]
Here \([v,b]\) is the line segment. The enlarged equation
\(H_{Sh}(x)=v\) has at most one solution on this disk.

**RT2.** Under (R), the following three compact score tests
suffice for exactly one adjusted triple tie in the entire plane.
It lies in \(B_R\), has positive orientation in the centroid
frame and is trivalent. Its three arms are proper with distinct
pair types, with only binary components allowed in addition.
Put \(L=1.6h/(1-r)\) and choose any \(B>R\).

1. On \(|x|=R\), some **same** label \(i=i(x)\) satisfies
   \(F_i(x)<.283\) and \(H_{Sh,i}(x)<.324\).
2. On \(R\le |x|\le B/r\), \(\min_i F_i(x)<.283\).
3. At each \(B\le |x|\le B/r\) there is one label \(i=i(x)\)
   such that \(F_i(z)<.283\) for **every** \(z\in\overline B_L(x)\).

The second and third tests can be weakened by replacing .283
with \(b_i\) for the omitted coordinate. The third can also be
replaced by the absence of one strict winner throughout each
slightly enlarged disk. The first test by itself gives at most
one adjusted triple in \(B_R\). The tests do not prescribe any
number of arms, jump locations, winner topology, angular order
or winding on a circle. They only concern posterior probabilities
on a compact set. They hold for the regular simplex with \(B=2L\).

**RT3.** A nonsimplex minimum-ratio witness satisfying the three
tests must have
\[
                       \|F(0)-b\|_\infty>6\cdot10^{-17}.
\]
Thus the geometric and displacement obligations can both be
expressed in terms of values of scores.

This transfers the counting argument of
[MM1–MM4](THREE_CELL_MIXING_MULTIPLICITY.md) to the Gaussian
bound. It does **not** assert the flat midpoint budget (M).
The extra conditions now concern where labels mix. Whether the
three tests and the small origin error follow for every worst
witness remains open.

## Paying for the receiver shift in the moment test

A direct comparison of flat and Gaussian slack would change
the middle label from \(A(x)\) to \(A(rx)\). The price-adjusted
change in slack is nonnegative by the winner rule, so an upper
bound on the former need not pay for the latter. Keep \(A(x)\)
throughout. There are two corrections, one for the Gaussian
weight and one for the shift in the law of the predictor.

By [PRJ2–PRJ5](THREE_CELL_PRICED_JUNCTION_RANK.md) the loss in
the minimum coordinate of \(b\) from \(1/3\) is below .05 and
the span below .086. Almost everywhere the middle label wins,
so \(F_{A(x)}(x)\ge b_{A(x)}>.283\). Consequently
\[
            0\le w(x)\le 2-2F_{A(x)}(x)\le M=1.44 .           \tag{1}
\]
This pointwise bound prevents concentration at the peak of a
Gaussian density ratio.

Take a rate slab with left endpoint \(l\) and a certified
upper bound \(c\) for \(W_T/\lambda^2\) there. Set
\[
 d=1-(l^{-2}-1)/2,\qquad C=c\exp(R^2/(2d)),\qquad
 Q=\tfrac12\mathbb E w(x+\lambda Z/\sqrt2).
\]
In coordinates \(x+\lambda z\), let
\(d\eta=w(x+\lambda z)\,dz/(2\pi)\), so
\(Q=\int e^{-|z|^2}d\eta\). Completing the square gives, with
\(d_r=1-\lambda^2/2\) and \(z_0=\lambda x/(2d_r)\),
\[
 \int e^{-|z|^2+d|z-z_0|^2}\,d\eta
 \le e^{|x|^2/(2d_r)} W_A/\lambda^2\le C .
\]
For \(t>0\) subtract \(e^{-dt^2}\) times this weight from
the weight defining \(Q\). Its positive remainder is bounded
by \(d(t^2-|z-z_0|^2)_+\), since \(1-e^{-u}\le u\).
Integrating by (1) and taking \(t^2=2C/M\) yields
\[
           Q\le C e^{-2d C/M}+dC^2/M=:Q_* .                  \tag{2}
\]
The shifted center of the remainder disk is unrestricted.

Use the outside width \(\sqrt{3/2}\,h\) in
[PM2](THREE_CELL_PREDICTOR_MASSES.md) and the notation
\(p_i,m_i,u_i,\bar u_i\) of PRJ4. The predictor uses the
actual middle label. Its mass law \(u\) is within total
variation
\[
             V=\phi(0)R\sqrt{2(1-l)/(1+l)}
\]
of its recentered law \(\bar u\), by the normal shift
\((1-r)x\) at standard deviation \(\lambda/\sqrt2\).
At a predictor price \(a\), PM2 uses
\(2a u_i+F_{t,a}(p_i)+B_{t,a}|m_i|^2\), with \(t\) the
reveal parameter. Take the minimum in each row over the
PRJ list and subtract \(2(.39)(u_i-\bar u_i)\) from that
minimum to define \(q_i\). These subtractions sum to zero.
Thus the **same three variables** satisfy
\[
\begin{split}
 \sum_i q_i&\ge 1-2Q_*,\\
 q_i&\le 2a\bar u_i+F_{t,a}(p_i)+B_{t,a}|m_i|^2
                         +2|a-.39|V
                  \qquad\text{for every retained }(t,a).
\end{split}                                                    \tag{3}
\]
This keeps the shift charge specific to the row. The original
box \([-10,10]\) suffices by the PM bounds and \(V<.02\).

Assume a bad direction in the first assertion of RT1. Use
[PRJ6–PRJ7 and the integer separation test](THREE_CELL_PRICED_JUNCTION_RANK.md#retaining-the-three-posterior-masses-in-the-moment-test).
Use the PRJ rate arithmetic with localization radius zero to
obtain \(c\), the floor loss and the price span. Replace the
PRJ padding of \(1/2500,1/1250\) on the latter two by \(10^{-8}\)
each. This includes the stated neighborhood of the segment,
since both the loss and span on the segment are bounded by the
endpoint allowances. Keep the angular constraints with
\(J=3r^2\) and \(\nu=3/2\), the same cost chords and the
same control of the almost missing direction. Use (3) for the
cost rows, rounding \(Q_*\) upward in units of \(10^{-7}\).
The integer covers give the following terminal contradictions.

| Rate slab | Leaves |
| --- | ---: |
| \([.902,.912]\) | 244 |
| \([.912,.925]\) | 259 |
| \([.925,.935]\) | 176 |
| \([.935,.945]\) | 163 |
| \([.945,.969]\) | 246 |
| \([.969,.986]\) | 122 |
| \([.986,1]\) | 76 |

The endpoint one only enters continuous scalar bounds.
For the width path the second tree in
[PM12](THREE_CELL_PREDICTOR_MASSES.md#the-mass-constraints-survive-integration)
already suffices. That calculation excludes a bad direction if
\(Q+.18V<.062\), by the common predictor price range and the
excluded sum .876. Inequality (2) gives this on all seven slabs.

## Counting the enlarged centers

At \(a^2=3/5\) use the Gaussian packing argument of
[BC7](THREE_CELL_BALANCED_CENTERS.md#packing-and-the-rank-bound).
For centers in \(\overline B_R\) its prefactor is at most
\[
 .0601\exp(R^2/(2-1.2\lambda^2))<.0608 .
\]
For a pair separated by at most \(1.55Sh/r\) the BC lower
charges exceeded the packing upper bound using .0605 by
more than \(1/1500\). The packing factor is at most two,
so the loss is at most .0006. For a larger separation use
[UC3–UC4](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md).
The two lower charges total more than .0654 and the new upper
bound is at most \((.0608/.0605)\,.06339<.0654\). These
are the original predictor laws, with no change in middle
label. This proves RT1.

## Crossing the two widths with one boundary test

On \(|x|=R\) take the label in the first test. Its first score
misses the padded price segment since \(1/3-.05-10^{-9}>.283\).
The same coordinate stays below \(1/3\) for the entire width
path. Indeed write \(q=h^2/s^2\in[5/8,1]\). The function
\(H_s(x)_i/q\) is a Laplace integral in \(q\), hence log
convex by Hölder. If \(q\) is the arithmetic interpolation
of the endpoints with weights \(1-t,t\), the coordinate is
at most .324 times the ratio of the arithmetic to geometric
interpolations. The logarithm of this ratio is at most
\(\log^2(8/5)/8<.028\). To see this, the log moment
generating function of a two-point variable with probabilities
\(1-t,t\) at the logs of the endpoints has second derivative
at most one fourth the squared range. Use Taylor at zero
through argument one. Now \(.324e^{.028}<1/3\).

Starting at any target in the padded segment in the probability
plane, move linearly to \(v\) at width \(h\) and then to width
\(Sh\) at fixed target \(v\). The target region is convex.
RT1 gives locally unique lifts, and the boundary test keeps
them in the disk. More explicitly the speed is at most
\(3000\lambda\) times target speed in sup norm on the first
part. On the second it is at most \(200/(\mathrm e r)\) per
unit width by \(s\|\partial_s H_s\|_\infty\le 2/\mathrm e\).
Thus the lifts extend to the endpoints and reverse uniquely.
The common count is at most one by RT1.

There is a single-width version useful with the
[JL1 localization](THREE_CELL_JUNCTION_LOCALIZATION.md).
If \(\min_i F_i(x)<.17\) on the circle, no enlarged balanced
center occurs on it. At a balanced center of width \(s\)
every \(F_i\) is at least \((1/3)^{s^2/h^2}\ge(1/3)^{8/5}>.17\)
by placing the mass outside a disk. In particular this version
holds if the full set \(\{\min_i F_i>1/3000\}\) avoids the circle.
The two-width test allows much more mixing at the lower rates.

## From a compact annulus to infinity

A winning point for label \(i\) has \(F_i\ge b_i>.283\).
Since \(e^{-1.6^2/2}<.283\), there is a strict winner of
that label within \(1.6h\) of its contracted position, by
[PP2](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md).
Thus from a winner at \(u\) we get a strict winner of that
label within \(L(1-r^n)\) of \(r^nu\) for every \(n\ge1\).

The third test omits one winning label on each closed disk
of radius \(L\) about the specified shell. There is a uniform
\(\epsilon>0\) for which that omission holds on disks of
radius \(L+\epsilon\), by continuity and compactness. Explicitly
the minimum over labels of the maximum of \(F_i-b_i\) over
each disk is continuous and strictly negative on the compact
shell. The same proof below only needs omission of strict
winners on the enlarged disks, with uniform enlargement.

Given \(|x|>B/r\), choose \(n\ge1\) with
\(B\le r^n|x|\le B/r\). For the omitted label at \(r^nx\)
there can be no winning point within \(\epsilon r^{-n}\)
of \(x\), by the preceding recurrence. In particular, there
are no exterior triple ties. Moreover \(\epsilon r^{-n}\)
tends uniformly to infinity with \(|x|\). Thus for the
unit-width convolution \(P_1(x)=\Pr(A(x+Z)=\cdot)\) the
minimum coordinate tends to zero at infinity. The
[SD1 degree transfer](THREE_CELL_SCORE_DEGREE_AND_JUNCTION_ORIENTATION.md)
now gives degree one on all sufficiently large receiver disks.
It compares the unique balancing translation at width one
with \(F-b\) after rescaling the domain by \(1/r\).

By the second test every adjusted triple lies inside \(B_R\).
There is exactly one, with positive orientation relative to the
unit-width centroid map. As in [MM4](THREE_CELL_MIXING_MULTIPLICITY.md),
the two independent contrasts give three local germs. G20 and
local stratification continue them to proper arms. A return
would use the same tag twice at the junction, which is impossible.
All further components are binary. This proves RT2 without
a growth hypothesis on flat midpoint cost.

In particular, when \(h\le1/2500\) the independent
[scalar exclusion](THREE_CELL_SCALAR_EXTERIOR_GAP.md#consequences-for-actual-maximizers)
already gives existence. In that case confinement of the
**whole-plane** JL1 mixing set inside \(B_R\) suffices under
(R), by the single-width version and exclusion of exterior
ties. The known JL1 statement on a fixed disk by itself does
not supply this whole-plane hypothesis.

## Calibration and the origin test

For the simplex take \(B=2L\). At each direction choose the
sector whose axis is farthest from that direction, at angle
at least \(120^\circ\). In units of the window width its mass
at displacement \(t\) is at most \((1-p(t))/2\), where \(p\)
is the mass of a sector seen on its own axis. Indeed on every
circle about the vertex the density decreases with angular
distance from the displacement. At angular separation
\(120^\circ\) reflection gives the displayed value. The
normal projections defining the on-axis sector have correlation
\(1/2\) and both thresholds are \(-\sqrt3\,t/2\). Differentiating
at the two faces gives
\[
 p'(t)=\sqrt3\,\phi(\sqrt3\,t/2)\Phi(t/2),\qquad p(0)=1/3.
\]
At radius \(R\), \(rR/h>.292\) and \(rR/(Sh)>.20\).
Integrating the derivative up to these two lower bounds with
\(\Phi(u/2)\ge1/2+.19u\) there gives respectively
\((1-p)/2<.283,.324\). Monotonicity proves the second test too.
At radius at least \(2L\) the farthest sector has distance at
least \(\sqrt3 L\). On the radius-\(L\) disk about the receiver,
the contracted mean still has distance at least
\(r(\sqrt3-1)L\) from that sector, so the Gaussian radial tail
is below .283. This checks all three tests with slack.

Finally, if \(\|F(0)-b\|_\infty\le6\cdot10^{-17}\), lift the
segment from \(F(0)\) to \(b\) starting at zero. It stays in
the padded region. RT1 places the unique junction within
\(3000\lambda(6\cdot10^{-17})<2\cdot10^{-13}\) of the origin.
[UA1](THREE_CELL_UNIFORM_ARM_COMPARISON.md) and
[OA2](THREE_CELL_ORIGIN_ARM_SURFACE_COMPARISON.md) then force
\(S'_r(A)>S'_r(T)\) for a nonsimplex. This contradicts
\(S'_r(A)=\alpha S'_r(T)\) with \(\alpha\le1\) at a
minimum-ratio witness, proving RT3. No estimate of this size
on the origin error has been assumed in the count.

## Replay

Run the [receiver checker](check_three_cell_receiver_transfer.py)
in the repository Python environment with assertions enabled.
It reuses the [PRJ checker](check_three_cell_priced_junction_rank.py)
and replays the [seven integer covers](three_cell_receiver_transfer.json)
with 1,286 terminal boxes. It checks the scalar guards for the
two widths, disk, exterior and simplex, and the margins needed
to apply the earlier BC, UC and PM certificates. Those earlier
proofs and the analytic implications are separate inputs.
