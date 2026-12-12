# Global two-probe bounds across .9

Let \(T\) be the regular Gaussian tripod and put
\(G_A(r)=S_r(A)-S_r(T)\) for a measurable three-partition with
each Gaussian mass \(1/3\). All statements below use positive
correlation. The comparison at the right endpoint uses a finite
list of upper bounds valid for **every** balanced width profile.
A bound optimized near one pair of moments can exclude profiles in
many different regions. The order of the operations matters. We
choose the bound **after** subdividing both moments. No conditional
support estimate for the second moment is needed.
[CT1–CT2](THREE_CELL_D900_CONTACT_9025.md) reuse these prices to
extend uniqueness through .900625 and test contacts through .9025.

## A uniform reserve at .9005

Use the [two physical probes](THREE_CELL_D900_JOINT_MOMENT_0920.md).
For the circular proportions \(p_i(t)\) at radius \(\sqrt{2t}\)
write
\[
 \beta_j=\int_0^\infty \phi_j(t)(p(t)-\mathbf1/3)e^{-t}\,dt,
 \qquad L(x,y)=(x,y-x,-y).
\]
Choose one labeling with \(\beta_1=L(x,y)\) decreasing, so that
\(x/2\le y\le2x\). Write \(\beta_2=L(u,v)\) in **that same labeling**.
The second pair has no ordering constraint. By Laguerre orthonormality
and \(0\le p_i\le1,\ \int p_i\,d\nu=1/3\), each squared component
of \(\beta_2\) is at most \(2\|\phi_2\|_2^2/9<1/4\). The checker
sums the squares of the physical coefficients.

Set aside the following regions where strict comparison already
holds on \([.892,.920]\).

* The [western wedge and its joins](THREE_CELL_D900_FINAL_WESTERN_WEDGE_0920.md)
  and the [upper strip](THREE_CELL_D900_FAR_WEST_125_0920.md)
  cover \(x\ge.138\) or \(y\ge.125\).
* For \(.124\le x\le.138,\ .0862\le y\le.125\), split at
  \(y=4x/5\) and \(y=.121\). Apply in order the
  [upper part of root 249](THREE_CELL_D900_RESIDUAL_ROOT249_UPPER_0920.md),
  [floor of root 250](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md)
  and [upper slices](THREE_CELL_D900_HIGH_X_ROOT_SLICES_0920.md).

**GP1.** Outside these regions, if \(|\beta_1|>.0259\), then the
independently aligned-arc gain at \(a=.9005\) is at most
\(-m=-.00000155\). In particular \(G_A(a)\le-m\) for any planar
partition with those moments, by circular rearrangement.

For the proof, the [single-probe comparison](THREE_CELL_D900_EXTERIOR_0892.md)
gives 47 upper bounds \(C+\eta\cdot\beta_1+\tau|\beta_1|^2\)
from 28 directed prices, including 18 mixtures with a label swap
and one equal-weight mixture with unequal probe penalties. The
latter uses the recentering at the two test moments and a fresh
radial Gram check. The [mixture identities](THREE_CELL_D900_FULL_0888.md)
use the same widths in both tests. Ordering the linear coefficients
in increasing order minimizes the pairing over label permutations.

The [joint residual completion](THREE_CELL_D900_JOINT_MOMENT_0920.md#joint-inverse-gram-and-exact-residual-completion)
at rate \(a\) gives 31 more upper bounds
\[
 C+\sum_{j=1}^2\eta_j\cdot\beta_j+
       \sum_{i,j=1}^2\Theta_{ij}\beta_i\cdot\beta_j,\qquad
 \Theta=2^{-24}\begin{pmatrix}15528480&-888617\\-888617&3148866\end{pmatrix}.
\]
The two probes stay fixed. Their columns in the Gram test divide
the physical coefficients of degree \(j\) by \(a^j\). Each test
checks positive definiteness of the residual in the balanced
radial space, exact balance of its step template and the angular
support integral on the full width simplex. Each joint intercept
includes the \(10^{-6}\) allowance of the
[box checker](check_three_cell_d900_band_joint.py).
All intercepts are rounded up to multiples of \(10^{-12}\).
The tests leading to these inequalities do not restrict the moments.
Only the final evaluation uses a region. Simultaneously permuting
both triples of coefficients thus gives six valid choices per
joint price, even on a tie in the first ordering.

Start with \([0,1/4]^2\times[-1/2,1/2]^2\). For a price \(P\)
at the center \(Z=(x,y,u,v)\) of a product of squares with half
sides \(s,t\), use the upper bound
\[
 P(Z)+s(|P_x|+|P_y|)+t(|P_u|+|P_v|)
 +6(\Theta_{11}s^2+2|\Theta_{12}|st+\Theta_{22}t^2).
\]
Indeed \(|L(h,k)|^2\le6s^2\) when \(|h|,|k|\le s\). Use
Cauchy–Schwarz on the cross term. For one probe omit the second
factor and use \(\tau\) in place of \(\Theta_{11}\).
Subdivide either square into four if necessary. Only integer
inequalities after clearing denominators can accept a price.
The choice of price to try may use floating point. In particular
the computation never infers a uniform sign from samples.

| Reason for stopping | Leaves |
| --- | ---: |
| Outside the ordered cone | 2,260 |
| Previously excluded strips | 23 |
| Inside the closed ball of radius .0259 | 23 |
| Single price at most \(-m\) | 5,029 |
| Joint price at most \(-m\) | 29,260 |

The 36,595 leaves exhaust the product, proving GP1.

## The interval crossing .9

**GP2.** The balanced tripod is the unique maximizer for
\(0<r\le1801/2000\) in every dimension \(d\ge2\), up to orthogonal
maps, label permutations and null sets. The fixed-rate balanced
low-influence voting consequence holds throughout.

Keep a planar partition fixed from \(.899\) to \(a\).
Outside the strips and the inner ball, the
[absolute reserve at .899](THREE_CELL_ROTATION_SLOPE.md#an-absolute-reserve-for-the-exterior)
is \(.00000154\). Its proof uses only the moments at this endpoint,
independently of the rate where a competitor might catch up.
Hermite positivity gives convexity of \(S_r(A)\), while the
[explicit tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md)
gives \(S_r''(T)<5.3\) throughout. The interpolated gain satisfies
\[
 G_A(r)\le -.00000154+\frac{5.3}{8}(.9005-.899)^2
            =-\frac{79}{1600000000}.
\]
This bound applies only in the stated exterior. The
[inner comparison](THREE_CELL_D900_BAND_09005.md) covers every
nonconstant profile in the ball. For constant widths, equality in
circular rearrangement requires arcs with fixed centers almost
everywhere, hence the tripod. Use the [previous interval](THREE_CELL_D900_BAND_08990.md)
and the same [dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).

## A smaller ball suffices for continuation

Put \(b=.900525=36021/40000\) and \(c=.9016\).

**GP3.** Every nonconstant balanced width profile with
\(|\beta_1|\le.006\) has strictly negative aligned-arc gain
throughout \([a,c]\). Outside the previously excluded strips,
every planar partition with \(|\beta_1|\ge.006\) satisfies
\(G_A(a)\le-m\).

For the first assertion keep the radial schedule, angular tests
and grid of the .9005 ball. Use rate \(c\) and radial tail
cap \(.00076\), repeating the annular Gram and support tests
at this rate. They give a deficit at least
\(.0278|\beta_1|^2\). Apply [SB1](THREE_CELL_D900_BAND_08965.md#the-single-probe-chord-on-a-subinterval)
on \([a,c]\subset[.899,.9025]\). The debit coefficient is less than
\(.0278\sqrt{1-c^2}/c\), so even a zero left reserve suffices in
the interior for nonzero moment. At zero moment the adverse energy
bound [TP4](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md)
forces constant widths. At \(a\) use the original inner comparison.

For the second assertion, on each [.9005 annulus](THREE_CELL_D900_BAND_09005.md)
multiply the normalized reserve by the square of the lower radius.
The smallest product is \(.0034(.02345)^2>m\). Apply GP1 on the
remaining exterior. This use of the annuli avoids any claim of an
absolute deficit arbitrarily near the tripod.

## Uniqueness and the next possible contact

**GP4.** GP2 extends to \(0<r\le b\). For any planar nontripod
and \(a<r\le c\),
\[
                  G_A(r)\ge0\quad\Longrightarrow\quad G_A'(r)>10^{-5}.
\]
Thus a weak comparison at \(c\) would prove uniqueness below \(c\).
The result here leaves the value at \(c\) open.

Use the [rotation proof](THREE_CELL_ROTATION_SLOPE.md#two-inequalities-for-one-fixed-partition)
with \(a,b,c,m\) as above. GP3 and equal-width rigidity supply
the absolute reserve at \(a\) for every potential competitor.
Write \(F=S_r(A)-1/3,\ t=S_r(T)-1/3,\ w=2v^2-1\).
For clarity the two coefficient tests used here are
\[
 (n/b+h)b^n\le k s^n+f(2v^n-w^n),
\quad
 \frac{2[(a/c)^n-1+n(c-a)/c]}{(c-a)^2}
 \ge h+dn/c-k(s/c)^n-f[2(v/c)^n-(w/c)^n].
\]
Use the first and second rows respectively.

| Test | \(v\) | \(s\) | \(h\) | \(d\) | \(k\) | \(f\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Upper | .9451 | .454 | 6.35168 | — | .57863 | 5.85009 |
| Reverse | .9132 | .001 | 87.95935 | 16.56651 | 1646.27155 | 81.3309 |

The rational tests through degree 49 and the decreasing geometric
and convex tails from degree 50 are as in (3) and (4) there.
In the first case, a nonnegative gain anywhere up to \(b\) after
\(a\) gives \(F(b)\ge t(a)\), hence \(F'(b)<1.0952\).
Since \(t'(a)>1.0346\), convexity bounds the gain by
\(-m+.0606(b-a)<0\). This proves the claimed extension.

In the second case the normalized left side decreases as \(c\)
is replaced by an increasing variable \(r\in(a,c]\), while the
right side with denominators \(c\) fixed in \(dn/c\) and \(r\)
in the powers increases. Thus the comparison holds at each \(r\).
For \(\delta=r-a,\ e=10^{-5}\), summing against the Hermite
weights and using \(2F(v)-F(w)\le2/3,\ F(s)\le t(s)\) gives,
if \(G_A(r)\ge0,\ G_A'(r)\le e\),
\[
 m\le -G_A(a)\le \delta e+\frac{\delta^2}{2}
 \left[\sup_{a\le u\le r}t''(u)-ht(r)-(dr/c)(t'(r)-e)
       +kt(s)+2f/3\right]_+ .
\]
Here the coefficient of \(F'(r)\) before substitution is
\(-\delta+\delta^2dr/(2c)<0\).
The right side is below \(m\) by more than \(2.59\cdot10^{-9}\)
on 512 directed panels. A competitor reaching zero cannot return
to zero from above. Its gain increases by more than \(10^{-5}(c-r)\)
between any such contact \(r<c\) and \(c\).

**GP5.** Three consequences follow.

* Any nonsimplex [minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
  must have \(10^{-90}<\theta<\arccos(.9016)\). Its slope
  \(F'=\alpha t'\), with \(\alpha\le1\), violates GP4 at smaller
  correlations. The lower angle cutoff is the
  [small-angle exclusion](THREE_CELL_WORST_RATIO_EXCLUSION.md).
* By [CR3](THREE_CELL_CROSS_ROTATION.md), the first Hermite
  weight of a competitive planar nontripod at \(c\) is below
  \(9/(8\pi)-.00000606\), since \(.16859(.006)^2>.00000606\).
  The finite detection criterion CR6 applies with this cutoff.
  No explicit successful level at \(c\) is claimed.
* For every real exponent sufficiently close to two, uniqueness
  holds through \(b\), and there is at most one coexistence
  correlation on \([b,c]\). Each nonsimplex maximizer there has
  correlation gain derivative above \(5\cdot10^{-6}\).
  Apply [real-power compactness](REAL_POWER_TRIPOD_PHASES.md)
  and the [RS4 argument](THREE_CELL_ROTATION_SLOPE.md#what-varying-the-exponent-adds)
  to GP4. Compactness supplies a neighborhood of exponent two
  without an explicit width.

## Replay

The [global price checker](check_three_cell_d900_global_prices.py)
uses the [rational prices and intercept caps](three_cell_d900_global_prices.json.xz).
The option --cover-only assumes the caps. The full command verifies
each of them before constructing the cover.
The [continuation checker](check_three_cell_rotation_9016.py)
uses the [.9005 inner data](three_cell_d900_band_09005_inner.json)
and the [.899 inner data](three_cell_d900_band_08990_inner.json).
It checks the previous annular reserves for coverage and size,
and recomputes the small-ball comparison at .9016. The original
.899 and .9005 inner price integrals, .899 exterior reserve and
standing strip comparisons are prior results with separate replays.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
.venv/bin/python -B research/plurality-stability/check_three_cell_d900_global_prices.py --workers 12
.venv/bin/python -B research/plurality-stability/check_three_cell_rotation_9016.py
~~~
