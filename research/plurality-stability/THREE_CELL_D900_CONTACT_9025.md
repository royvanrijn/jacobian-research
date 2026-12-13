# Balanced three-cell stability through .900625 and a quantitative test at .9025

Write \(G(r)=S_r(A)-S_r(T)\) for the gain of a balanced measurable
Gaussian three-partition over the regular tripod. Put
\[
 a=.9005,\qquad b=.900625,\qquad c=.9025,\qquad m=.00000575.
\]
Use the [physical D900 probes](THREE_CELL_D900_JOINT_MOMENT_0920.md)
of the circular proportions in the plane. Thus the moments of a fixed
partition stay fixed while the correlation varies. Write
\(\beta_1=(x,y-x,-y)\) in descending order, \(B=|\beta_1|\),
and retain the same labels for \(\beta_2\).

**CT1.** In every \(d\ge2\) the tripod uniquely maximizes stability
for \(0<r\le b\), up to orthogonal transformations, label permutations
and null sets. The fixed-rate balanced low-influence voting transfer
holds throughout. For a planar nontripod and \(a<r\le c\),
\[
 G(r)\ge0\quad\Longrightarrow\quad
 B\in(.01675,.039)\cup(.044,.097),\qquad G'(r)>.00025.
\]
In particular a nonsimplex [minimum-ratio witness](THREE_CELL_RANK_ROUNDING.md#a-single-worst-partition-and-all-angle-tests)
must have \(10^{-90}<\theta<\arccos(c)\), by the slope identity
\(S'_r(A)=\alpha S'_r(T)\) with \(\alpha\le1\) and the
[small-angle exclusion](THREE_CELL_WORST_RATIO_EXCLUSION.md).

**CT2.** An upper bound of \(2.34\cdot10^{-6}\) on \(G(c)\) in
the two indicated open annuli would imply unrestricted uniqueness
through **.9016 inclusive**. A weak comparison \(G(c)\le0\)
there would suffice for all \(0<r<c\). [WC1–WC2](THREE_CELL_D900_WEIGHTED.md)
prove both bounds with strict slack and include the right endpoint.
The first is a tolerance on the gain of one fixed
partition, derived below by integrating its differential inequality.

## Prices at the two endpoints

Use the [GP1 exclusions](THREE_CELL_D900_GLOBAL_PRICES.md#a-uniform-reserve-at-9005)
on the entire interval. Thus \(x<.138,\ y<.125\) and either
\(x<.124\) or \(y<.0862\). The following estimates apply outside
the excluded strips. Prices always bound the independently aligned
arc gain, hence the gain of every actual partition with those widths.

1. For \(B\le.01675\), nonconstant profiles lose throughout
   \([a,c]\). At \(c\) the coefficients of \(B^2\) in the deficit
   are at least .0277, .0327 and .002 on the three closed intervals
   with successive ends \(0,.006,.012,.01675\). The first uses the
   original [.9005 ball](THREE_CELL_D900_BAND_09005.md), replayed
   at \(c\), and the other two use fresh radial schedules. Their
   radial tail caps are \(652654909/10^{12}\). The corresponding
   reserves at \(a\) are .0277, .0527 and .0395. For each pair
   \(L,R\), the checker verifies
   \((\sqrt{u(a)L}+\sqrt{u(c)R})^2\) exceeds the
   [SB1 debit](THREE_CELL_D900_BAND_08965.md#the-single-probe-chord-on-a-subinterval)
   of less than .005413, with \(u(r)=\sqrt{1-r^2}/r\).
   At zero moment [TP4](THREE_CELL_D900_TWO_PROBE_RELATIVE_CHORD_0920.md)
   excludes nonconstant competitive widths. For constant widths use
   [equal-width rigidity](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).

2. For \(B\ge.01675\) the gain at \(a\) is at most \(-m\).
   Up to .02345 use the existing annular reserves multiplied by
   the squared lower radius of the part used. On \([.02345,.0259]\)
   use the first two angular sectors when \(100x\ge83y\). Indeed
   \(x/y=\cos\varphi/\cos(\pi/3-\varphi)\) decreases on the ordered
   sector and is below .83 at \(40^\circ\). In the second sector
   refining the width grid to 1002 and the radial density to 2500
   gives a coefficient of .01047. On the remaining region, including
   the part of the third sector beyond .02345, use the first product
   cover below, which gives .0000062. A second cover gives a
   deficit of .0000078 on the whole region \(B\ge.035\).

3. For \(B\ge.097\) the gain at \(c\) is at most \(-.000006\).
   Here a joint price alone suffices on each accepted product.
   Fix the actual partition and use Hermite convexity of \(S_r(A)\)
   and \(S_r''(T)<5.5\) from the [tripod formula](THREE_CELL_SCALED_HERMITE_CHORD.md).
   The interpolation loss is at most \(5.5(c-a)^2/8=.00000275\).
   This proves strict comparison throughout for these moments.

### Reusing bounds across regions

The three covers use the integer tests of
[GP1](THREE_CELL_D900_GLOBAL_PRICES.md), with different stopping
rules. At \(a\) reuse the 28 single-probe records with finer
resolution for record 15 (zero-based). Add seven equal-weight
mixtures using [recentered radial interpolation](THREE_CELL_D900_EXTERIOR_0892.md#oriented-mixtures-with-different-probe-penalties)
and five joint prices to the earlier 31. The extra mixtures
cost only a new Gram check and the two discounts from the old
tests. The full intercept calculation is repeated for the refined
record. At \(c\) take 29 joint packets with the same physical
probes and penalty matrix, changing the tail allowance to .000025
and recomputing the completion and the entire signed support
integral. In all covers apply all simultaneous label permutations.
The six choices per packet require no assumption on the second
label order.

| Rate | Below cutoff or assigned to annuli | Outside order | Excluded strips | Single price | Joint price | Total leaves |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| .9005, general | 324 | 15,352 | 23 | 15,278 | 32,636 | 63,613 |
| .9005, \(B\ge.035\) | 21 | 80,063 | 23 | 72,452 | 29,878 | 182,437 |
| .9025 | 189 | 59 | 81 | 0 | 25,277 | 25,606 |

At \(a\) the first stopping rule up to .02345 only removes a product
from the price calculation. The first two comparisons above account
for it, together with the two sectors through .0259. The second
cover stops only strictly below .035 for its inner cutoff. At \(c\)
stop only for boxes **strictly** below .097,
so the entire boundary at .097 is priced.

## Interpolation with a positive upper bound

On two parts of the remaining annulus, three single-probe prices
at \(c\) suffice. The table gives a lower bound \(L\) on the loss
at \(a\) and an upper bound \(R\) on the gain at \(c\). The first
left bound uses \(.0253(.01675)^2\) and the second uses step 2.

| \(B\) | \(10^6L\) | \(10^6R\) | Square leaves |
| --- | ---: | ---: | ---: |
| \([.01675,.019]\) | 7.09 | 90 | 121 |
| \([.019,.035]\) | 5.75 | 61 | 172 |

The right bounds use the GP1 first-moment square test, starting
from \([0,1/8]^2\) since \(x,y\le B\). On a square with half-side
\(s\), bound the variation of \(E=2(x^2-xy+y^2)\) by
\(s(\|\nabla E\|_1+6s)\) at its center. Discard squares missing
the closed annulus or the ordering. For a price
\(P=w+ix+jy+\tau E\) use the center upper
\(P+s(\|\nabla P\|_1+6\tau s)\). Bisect both sides if needed.

For \(0\le\lambda\le1/16\) Hermite convexity gives
\[
 G(a+\lambda(c-a))\le -(1-\lambda)L+\lambda R+
                 5.5\lambda(1-\lambda)(c-a)^2/2 .
\]
The right side increases and is strictly negative at \(1/16\),
where the correlation is \(b\). This allows an error at \(c\)
much larger than the loss at \(a\). It proves the comparison
through \(b\) for the entire ball of radius .035, using step 1
at the center.

## The rotation tests

Write \(F(r)=S_r(A)-1/3\), \(t(r)=S_r(T)-1/3\). Use
[the two rotation inequalities](THREE_CELL_ROTATION_SLOPE.md#two-inequalities-for-one-fixed-partition),
with the following rational parameters in (3) and (4).
The two auxiliary rates \(s\) lie inside the known interval.
The passage from the reverse test at \(c\) to each smaller \(r\)
uses the monotonicity in [GP4](THREE_CELL_D900_GLOBAL_PRICES.md#uniqueness-and-the-next-possible-contact).

| Test | \(v\) | \(s\) | \(h\) | \(d\) | \(k\) | \(f\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Upper | .9464 | .42 | 6.08844 | — | .44200 | 5.71769 |
| Reverse | .914 | .001 | 88.29353 | 16.59928 | 1613.36927 | 81.80971 |

The checker verifies each power inequality for degrees 1 through 49
and the monotone geometric and convex tail conditions at 50 and 51.
Summing the upper inequality against the Hermite weights gives
\(F'(b)<1.09616\) if \(F(b)\ge t(a)\), a necessary condition
for catching up in \((a,b]\). Since \(t'(a)>1.03468\), convexity
bounds \(G(r)\) for \(B\ge.035\) above by
\(-.0000078+.06148(b-a)<0\) there. Use
[GP2](THREE_CELL_D900_GLOBAL_PRICES.md#the-interval-crossing-9) below
\(a\) and the same [dimension reduction and voting transfer](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).

The reverse inequality uses the second row. Set \(\delta=r-a\),
\(D=kt(s)+2f/3\), \(U_r=\sup_{a\le u\le r}t''(u)\). Just as in
[GP4](THREE_CELL_D900_GLOBAL_PRICES.md#uniqueness-and-the-next-possible-contact),
the two-step inequality and the known comparison at \(s\) give
\[
 F(a)\ \ge\ F(r)-\delta F'(r)
     +\frac{\delta^2}{2}\big[hF(r)+(dr/c)F'(r)-D\big].
\]
The total coefficient of \(F'(r)\) is negative. Thus if
\(G(r)\ge0\) and \(G'(r)\le e=.00025\), we have
\[
 m\le -G(a)\le \delta e+\frac{\delta^2}{2}
 \left[U_r-ht(r)-(dr/c)(t'(r)-e)+D\right]_+ .
\]
The directed upper on 256 panels falls short of \(m\) by more
than \(9.59\cdot10^{-8}\). The derivative sign at a zero precludes
a return to zero from above.

This also excludes a closed annulus in the middle. At \(c\), six
additional single-probe prices and the same first-moment square
test give \(G(c)\le-5\cdot10^{-7}\) for \(.039\le B\le.044\)
in 352 leaves. Any nonnegative gain earlier in the interval would
remain nonnegative at \(c\). This proves CT1.

## Retaining the gain in the reverse inequality

Suppose a nontripod has caught up by \(r_0=.9016\). By CT1, for
this same partition \(G\ge0\) and \(G'>0\) on \([r_0,c]\).
Instead of dropping \(G(r)\) from the reverse inequality, keep its
unscaled term. Bound \(t(a)\) from above by Taylor expansion
at \(r\), using \(t''(r)\) since \(t''\) is increasing by Hermite
positivity. Inside the bracket use \(F(r)\ge t(r)\) and
\(F'(r)\ge t'(r)\). Then
\[
 \delta G'(r)-G(r)\ge m-K(r)\delta^2,\qquad
 K(r)=\tfrac12\big[t''(r)-ht(r)-(dr/c)t'(r)+D\big].
\]
This gives a quantitative endpoint test at **every**
\(r_0\le z<c\) with \(G(z)\ge0\). Integrate
\((G(r)/(r-a))'\) from \(z\) to \(c\) to obtain
\[
 G(c)\ \ge\ \frac{c-a}{z-a}G(z)
     +m\left(\frac{c-a}{z-a}-1\right)-(c-a)\int_z^c K(r)\,dr .
\]
On \([r_0,c]\), 256 equal directed panels give a mean of \(K\)
below 1.313. At \(z=r_0\) the last two terms therefore exceed
\(2.34\cdot10^{-6}\).
This proves CT2, including equality at the earlier rate. A bound on
the independently aligned arc gain would also suffice.

**Using the actual left deficit.** There is no need to take the
worst reserve over the whole annulus. For a fixed competitor the
argument works with \(m\) replaced by \(-G(a)\) at every step
of the integration. A tie or improvement by .9016 therefore forces
\[
             G(c)+\frac9{11}G(a)>-2.3634\cdot10^{-6},
\]
since \((c-a)/(r_0-a)-1=9/11\) and
\(1.313(c-a)(c-r_0)=2.3634\cdot10^{-6}\).
Thus one can add upper prices at the two rates on **the same
moment box** and compare the weighted sum to a single threshold.
For example on \(B\ge.035\) outside the GP1 strips, the left
deficit of .0000078 makes an upper bound of .00000401 at \(c\)
sufficient. The weighted test also retains any further improvement
of the left price on a smaller region.

The moment restriction gives a second test. By
[CR3](THREE_CELL_CROSS_ROTATION.md) the first Hermite weight of
every planar nontripod tying or beating the tripod at \(c\) is
strictly below \(9/(8\pi)-.0000473\), since
\(.16859(.01675)^2>.0000473\). Thus CR6 applies at \(c\).
No successful finite level is assumed.

For [real powers](REAL_POWER_TRIPOD_PHASES.md) sufficiently close to
two, compactness and the local barrier extend uniqueness through
\(b\), with some positive extension beyond \(b\). On \([b,c]\)
there is at most one coexistence correlation, and the gain derivative
of any nonsimplex maximizer exceeds .000125. This follows by the
[RS4 argument](THREE_CELL_ROTATION_SLOPE.md#what-varying-the-exponent-adds)
using CT1. No uniform exponent width up to correlation one follows.

## Reproduction

The [checker](check_three_cell_d900_contact_9025.py) and
[additional rational inputs](three_cell_d900_contact_9025.json.xz)
use the [GP1 checker](check_three_cell_d900_global_prices.py),
[GP1 data](three_cell_d900_global_prices.json.xz) and
[.9005 inner data](three_cell_d900_band_09005_inner.json).
The unchanged .9005 estimates are prior inputs with their own
replays. The default command checks the changed single price,
five added left joint prices, 29 right joint prices, nine right single
prices, the inner comparisons, three product covers, three square
covers and the analytic bounds.
The option --cover-only assumes the directed price and inner bounds.

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_contact_9025.py --workers 12
~~~
