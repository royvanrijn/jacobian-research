# Scalar profiles at infinity and a bound from the positions of switches

A possible failure of the adjusted-score degree argument produces
a stationary one-dimensional profile with a high priced energy
in **every** translate. We prove two restrictions.

1. For \(.899\le r<1\), every pair of adjusted scores separates
   by more than .01 somewhere on \([-4,4]\). This excludes the
   entire fractional alternative, including a shared pair repeated
   on arbitrarily many intervals. All switches of any remaining
   profile must lie in \((-5,5)\). There is a uniform finite
   bound on their total number in the remaining band.
2. For \(0<\sqrt{1-r^2}\le1/2500\) **no** full-label
   one-dimensional profile of this kind exists. This includes
   arbitrary repeated orders and infinitely many walls.
   Thus the adjusted-score map of any actual maximizer has
   an exhaustion of absolute degree one in this range.

The confinement theorem uses the translated floors. The
small-noise exclusion uses only the unshifted floor. A gap on each side confines all the switches. We
then start from the two ends of the word and count crossing
pairs. In the last case, weighting the tie equations by the
positions of the switches makes each pair interaction carry
a factor of its separation. Neither result assumes the near-one
simplex theorem or an incoming approximation to a tripod.

## Hypotheses and scope

Put \(h=\sqrt{1-r^2}\), \(k=(1-r)/h\), \(\lambda=h/r\),
\(\alpha=\arccos r\), and \(N_T=1-S_r(T)\) for the regular
three-cell simplex \(T\). Use centered prices \(\beta\) satisfying
[PRJ2](THREE_CELL_PRICED_JUNCTION_RANK.md#the-allowed-target-region)
and the [pure quota inequality PE1](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#price-bounds-from-the-quota-endpoints)
with the value replaced by \(S_r(T)\). Thus
\[
 2\beta_i\le N_T-2(1-r)/3,\qquad
 -\beta_i\le N_T-\alpha/\pi-(1-r)/6,\qquad
 \operatorname{osc}\beta\le
 \tfrac32[N_T-\alpha e^{-.431^2/(1+r)}/\pi]-(1-r)/3 .
                                                                    \tag{SX1}
\]
Consider a measurable \(B:\mathbb R\to\Delta_3\) with all three
masses positive. Assume
\[
 \begin{split}
 B_i(x)>0&\ \Longrightarrow\
 (T_r B)_i(x)-\beta_i=\max_j((T_r B)_j(x)-\beta_j)
                              \quad\text{a.e.},\\
 \mathscr F(B(q+\cdot))&\ge S_r(T)\quad(q\in\mathbb R),\qquad
 \mathscr F(f)= S_r(f)-2\beta\cdot\int f\,d\gamma_1 .
 \end{split}                                                       \tag{SX2}
\]
The energy lower bound follows for escaping charts of actual
balanced maximizers from [TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains).
In particular these hypotheses apply to the
[one-dimensional reduction SD5–SD6](THREE_CELL_SCORE_DEGREE_AND_JUNCTION_ORIENTATION.md#a-common-support-continuum-forces-a-one-dimensional-stationary-chart).

## A gap bound for the union of two labels

Write \(g=B_1+B_2\), \(d=B_1-B_2\),
\(D=T_rd-(\beta_1-\beta_2)\), and \(\theta=2/3-\beta_3\).
We prove
\[
                       \sup_{[-4,4]} |D|>.01 .                   \tag{SX3}
\]
By symmetry this applies to every pair. Suppose it fails. Since
the larger adjusted pair score is
\((T_rg+\beta_3+|D|)/2\), the closed essential support \(E\)
of \(g\) satisfies
\[
             T_rg(x)\ge\theta-.01/3
                          \quad (x\in E\cap[-4,4]).
\]
This follows first at almost every point where \(g>0\), then by
continuity. The bound \(N_T\le3\alpha/(2\pi)\), (SX1) and the
scalar checks below give
\[
 \begin{split}
 k<.231,\quad h<.44,\quad \operatorname{osc}\beta<.62k,\quad
 .59<2/3-N_T/2+(1-r)/3\le\theta<.75 .
 \end{split}
\]

First \(E\) hits \([-1,1]\). Otherwise reflect if needed so
its closest point is \(a>1\). There \(T_rg(a)\le
1-\Phi(ka)+1-\Phi(a/k)\). But some pair label wins at \(a\),
so \(2T_rg(a)-1\ge-\operatorname{osc}\beta\).
This is impossible since
\(2\Phi(k)-1-2(1-\Phi(1/k))\ge
2k(\phi(.231)-\phi(1/.231))>.62k\), by the Gaussian tail bound.

Set
\[
 t=\theta-.004,\qquad c=\Phi^{-1}(3/2-t),\qquad
 L=\min(2,\Phi^{-1}(t)/k).
\]
For \(x\in[-L,L]\setminus E\) both bounding points \(a<x<b\)
of the gap belong to \([-4,4]\). Indeed at least one endpoint
is there by the central hit. If only \(a\) were there, then
\(T_rg(a)\le\Phi(ka)+1-\Phi((4-ra)/h)
\le t+1-\Phi(2/.44)<\theta-.01/3\).
This argument includes an infinite right endpoint. Reflect for
the other side.

If \(a\le0\), then
\[
        t\le T_rg(a)\le\Phi(ka)+1-\Phi((b-ra)/h)
\]
implies \(b-ra\le hc\). If \(b\ge0\), the reflected estimate
gives \(rb-a\le hc\). At least one estimate applies. Subtract
\((1-r)b\) in the first case or add \((1-r)a\) in the second.
Thus
\[
             r(b-a)\le hc+(1-r)|x| .
\]
Compare the Gaussian law at \(x\) to the nearer endpoint, using
the total variation bound \(\phi(0)r|x-a|/h\) or its counterpart.
For every \(|x|\le L\), including points of \(E\), this gives
\[
 T_rg(x)\ge t-\tfrac15(c+k|x|),\qquad
 p:=\int g\,d\gamma_1\ge
 (t-c/5)(2\Phi(L)-1)-\tfrac4{25}k(1-e^{-L^2/2}) .             \tag{SX4}
\]
Here we used \(T_r\)-invariance of the measure and
\(2\phi(0)<.8\).

## The same contrast in the energy

Let \(\delta=\beta_1-\beta_2\). The excess in \(\mathscr F(B)\)
over the value for \((g/2,g/2,1-g)\) is
\[
 \tfrac12\langle d,D\rangle-\tfrac12\delta(\mathbb E D+\delta)
              \le\tfrac12\mathbb E|D|+\tfrac18(\mathbb E|D|)^2
              <.0051.
\]
Indeed \(|d|\le1\), \(|D|\le 1+.62k\), and
\(\gamma_1([-4,4]^c)<.00007\). For the shared pair the stability
is \(1-2p+\tfrac32\langle g,T_rg\rangle\), where
\(\langle g,T_rg\rangle\le p^2+rp(1-p)\) by the Hermite expansion
and \(0\le g\le1\). Consequently
\[
 1-\mathscr F(B)\ge (3\theta-3/2)p-2\theta+4/3
                     +\tfrac32(1-r)p(1-p)-.0051
                  > N_T+.004 .                                  \tag{SX5}
\]
The last comparison contradicts (SX2). It needs the lower
bound on \(p\) from the very same two labels.

The [directed scalar check](check_three_cell_scalar_exterior_gap.py)
uses intervals of width .002 starting at .899 in \(r\) and .590
in \(\theta\), stopping at 1 and .750. The upper bound on \(N_T\)
in each rectangle uses the lower rate and the exact simplex
formula. Discard only rectangles strictly below the lower bound
on \(\theta\) from (SX1). In (SX4) use the lower \(\theta\) and
upper \(k\) to define \(t,c,L\). This repeats the proof on the
possibly smaller window with these relaxed parameters. The lower
integrand there is positive. In (SX5) use the lower \(\theta\)
in the coefficient of \(p\), upper \(\theta\) in the subtraction
and upper \(r\) in \(1-r\). By concavity it suffices to test
the lower \(p\) and 1. The minimum margin above \(N_T\) on the
3,535 retained rectangles exceeds .0048.

## A finite count on bounded intervals

All adjusted contrasts are analytic and nonzero as functions
by (SX3). Thus \(B\) is ordinary up to null sets, with locally
finitely many switches. On \([-L,L]\), \(L>0\), their number
is less than
\[
            3\left[\mathrm e (L+4)^2/\lambda^2+2\log 100\right].
                                                                  \tag{SX6}
\]
If one contrast has \(n>0\) distinct zeros there, evaluate the
interpolation remainder at its witness in (SX3). Its \(n\)-th
derivative has supremum at most \(\sqrt{n!}/\lambda^n\) by
differentiating the Gaussian density and using Cauchy–Schwarz
with the Hermite polynomial. Hence
\(.01<((L+4)/\lambda)^n/\sqrt{n!}\).
Use \(n!\ge(n/\mathrm e)^n\) and
\(n\log(n/b)\ge n-b\) with \(b=\mathrm e(L+4)^2/\lambda^2\).
Sum over the pairs.

This extends the [grouped exclusion OS4–OS7](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md)
and [uniform local count](THREE_CELL_EXTERIOR_LOGARITHMIC_MIXING.md#uniform-local-wall-count-for-scalar-charts)
to every compact subinterval of \([3/4,1)\) for actual escaping
profiles. Formula (SX6) itself is for \([.899,1)\).

## Excluding all scalar profiles when the noise width is at most 1/2500

Assume \(0<h\le H=1/2500\). Put \(r_0=\sqrt{1-H^2}\),
\(N_B=1-S_r(B)\), and let \(\phi,\Phi,\bar\Phi\) be the standard
normal density, distribution and upper tail. Since
\(\alpha\le h/r,\ N_T\le3\alpha/(2\pi)\), (SX1) and (SX2) imply
\[
 \operatorname{osc}\beta<.282h,\qquad
 -\beta_i\le h/(2\pi r),\qquad
 \frac{\pi N_B}h\le\frac5{2r}<2.50001 .                          \tag{SX7}
\]
Here \(h/2\le k=h/(1+r)<.500001h\). By (SX3)–(SX6) the
profile has a locally finite word of ordinary intervals. We
call a change in the a.e. label a switch. Each of the two
incident labels is a top adjusted winner at the switch.

### No switches outside a fixed interval

At a switch the largest two raw probabilities differ by at
most the price span, so the largest is at most \(.5+.282h\).
Throughout distance \(h/2\) it is at most
\(.5+.282h+\phi(0)/2<.701\) by total variation. On that window
the conditional disagreement is at least .299.

Consider the twelve intervals
\([.76+.006j,.765+.006j]\), \(0\le j<12\).
A switch in each would give twelve disjoint windows of length
\(h\) in \([0,.84]\), costing at least
\(12h\phi(.84)\cdot .299\) in \(N_B\), contrary to (SX7).
Fix a switch-free interval \([z,z+.005]\) from this list.
If there is any switch farther right, let \(a\) be the first.
The incident left label occupies \((z,a)\), so its score at
\(a\) before pricing is at least
\(\Phi(ka)-\bar\Phi((ra-z)/h)\). Here
\[
 ra-z\ge .005-(1-r_0)\cdot .84>.004.
\]
At the tie this would force a price difference at least
\[
 2\Phi(.76 k)-1-2\bar\Phi(.004/h)
 \ge h\left[.76\phi(C)-2\phi(10)/.004\right]>.282h,\qquad
 C=.00017 ,
\]
using \(\bar\Phi(b)\le\phi(b)/b\) for \(b>0\). This is
impossible. Reflect the argument to the left. The word is
therefore finite, with switches in \([-.84,.84]\) and
\(|ka|\le C\) at each switch.

### Separation from the ends inward

At a switch \(a\) from \(i\) to \(j\), suppose the left
interval extends at least \(Lh\) from \(a\). Write \(c=ka\).
In the source coordinate \(y=(x-ra)/h\) the step is at \(c\)
and the conditional law at \(a\) is standard normal.
Write \(e_L=\bar\Phi(L-C)\) with \(e_\infty=0\). The left side
of \(c\) misses at most \(e_L\) of label \(i\) in this law.
Label \(j\) has total probability at least
\(\Phi(c)-e_L-.282h\) by the tie. At most \(e_L\) of it lies
on the left, so the right side misses at most
\[
 \epsilon=.8C+.282H+2e_L
\]
of label \(j\). Use the following two rows.
\[
 \begin{array}{c|c|c}
 L&z&D\\ \hline
 \infty&3.45&3.4\\
 3.4&3.08&3
 \end{array}
\]
In each row \(\epsilon<\bar\Phi(z)\). We show that the
next interval extends at least \(Dh\).

At \(a+ht\), \(t\ge0\), the new law in the same source
coordinate is \(N(u,1)\), \(u=rt\). Its likelihood ratio
increases in \(y\). Thus the missing right part costs at most
the upper tail above \(z\) in this law. For \(.3\le t\le D\)
the raw score of \(j\) is at least
\[
                  \Phi(u-C)-\Phi(u-z)>.51 .
\]
This follows by unimodality and the two endpoints
\(.3r_0,D\). It forces strict victory after pricing.

For \(0\le t\le .3\), compare each contrast of \(j\) against
a rival with its value for the exact step \(i\) to \(j\)
at \(c\). The derivative with respect to \(u\) differs by at
most
\[
 2\sqrt{\epsilon+e_L}\sqrt{(1+u^2)e^{u^2}}<\phi(.3+C).
\]
Indeed the discrepancy is bounded by 2 and is supported
on standard mass at most \(\epsilon+e_L\). Apply
Cauchy–Schwarz with the likelihood derivative
\((y-u)e^{uy-u^2/2}\). The perfect step gives derivative
\(2\phi(u-c)\) against \(i\) and \(\phi(u-c)\) against
the third label. Both actual contrasts strictly increase.
Since \(j\) is a winner at \(a\), it wins strictly on the
entire indicated right interval.

Thus the first gap is at least \(3.4h\), the second at
least \(3h\), whenever they exist. Reflection gives the
same bounds from the other end.

### Counting short crossings

For any selected switches \(a\) whose adjacent gaps on both
sides are at least \(Dh\), \(3\le D\le3.4\), we have
\[
 \frac{\pi N_B}h
 \ge .999\left(1-e^{-(1+r_0)D^2/4}\right)
                     \sum_{\rm selected} e^{-a^2/2}.             \tag{SX8}
\]
Indeed, count pairs \(X,Y\) crossing a selected switch with
\(|Y-X|<Dh\). These events are disjoint and each gives a
disagreement. The midpoint and displacement are independent
centered normals of variances \((1+r)/2\) and \(2h^2/(1+r)\).
For displacement of magnitude \(b\), the midpoint interval
for crossing has length \(b\) about \(a\). There its density
is at least \(.999\phi(a)\), since the ratio is bounded below
by \(\exp(.84^2/2-(.84+1.7H)^2/(1+r_0))\).
Integrate the truncated absolute first moment of displacement,
using that its standard deviation is at least \(h\).

If there are at least four switches, select the first two
and last two with \(D=3\). The right side exceeds 2.776,
contradicting (SX7). At least two switches are needed for
full support. With exactly two, stationarity and
[ordered quantile convexity OS1–OS2](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md#convexity-in-the-ordered-boundary-quantiles)
give \(\mathscr F(B)\le S_r(B_{\rm bal})\), where \(B_{\rm bal}\)
has the same order with equal masses. Apply (SX8) to that
profile at \(D=3\). Its switches are at
\(\pm\Phi^{-1}(2/3)\), of magnitude between .4 and .431.
The normalized disagreement exceeds \(1.80>3/(2r_0)\),
contradicting (SX2).

### Three switches and the signed position identity

Write \(a_1<a_2<a_3\) for the switches, with consecutive
labels \(\ell_0,\ldots,\ell_3\) and jumps
\(d_j=e_{\ell_{j-1}}-e_{\ell_j}\). Both gaps are at least
\(3.4h\). Put \(D_j(v)=d_j\cdot\mathbb E B(a_j+h(Z-v))\)
for a standard normal \(Z\). The actual ties give
\(D_j(ka_j)=d_j\cdot\beta\). At zero drift the step expansion
gives
\[
 D_j(0)=\sum_{l<j} d_j\cdot d_l\,\bar\Phi((a_j-a_l)/h)
        -\sum_{l>j} d_j\cdot d_l\,\bar\Phi((a_l-a_j)/h).
\]
Weight by \(a_j\) before summing. The exact result is
\[
 \sum_j a_jD_j(0)=
 \sum_{l<j} (a_j-a_l)(d_j\cdot d_l)\,\bar\Phi((a_j-a_l)/h)
 \ge -h Q,\qquad Q=4\phi(3.4)+2\phi(6.8),                         \tag{SX9}
\]
by Mills' inequality. The factor \(a_j-a_l\) controls the
interaction even at gaps of order \(h\).

For \(|v|\le C\) we have
\[
 D'_j(v)=2\phi(v)+\sum_{l\ne j}d_j\cdot d_l\,
                \phi((a_l-a_j)/h+v)
 \ge 2P,\qquad P=\phi(C)-2\phi(3.4-C)>0.
\]
Thus \(a_j[D_j(ka_j)-D_j(0)]\ge hP a_j^2\) for **either**
sign of \(a_j\). Write \(X^2=\sum_j a_j^2\). Summing by
parts after subtracting the minimum price gives
\[
 h(P X^2-Q)\le\sum_j a_j d_j\cdot\beta
 \le\operatorname{osc}\beta\big((a_3)_++(-a_1)_+\big)
 \le .282h\sqrt2 X .
\]
Indeed the coefficients of the interior labels are the two
positive gaps, and those of the outer labels are \(a_1,-a_3\).
The positive root is below 1.022. By Jensen,
\(\sum_j e^{-a_j^2/2}\ge 3\exp(-1.022^2/6)\). Now (SX8)
with \(D=3.4\) gives \(\pi N_B/h>2.510\), contradicting
(SX7). This exhausts the orders without a restriction on
repeated labels.

## Confinement for the whole gap

Return to arbitrary \(.899\le r<1\). Under (SX1)–(SX2) every
switch lies in \((-5,5)\). In particular **no infinite word**,
even with increasingly sparse switches on both tails, can
occur in this scalar reduction. By (SX6) the total number is
less than \(3[81\mathrm e/\lambda^2+2\log 100]\). For the
remaining finite words we can restrict to \(h>1/2500\) by
(SX7)–(SX9).

### A translated lower bound using all switches together

Let \(E\) be the switch set, \(P_i(t)=\mathbb E B_i(t+hZ)\)
and \(\beta_*=\min_i\beta_i\). At each \(a\in E\) and for
each \(i\) at least one rival has adjusted score at least that
of \(i\). Hence \(P_i(ra)\le(1+\beta_i-\beta_*)/2\).
A shift by \(d\) can raise a Gaussian mass \(p\) to at most
\(\Phi(\Phi^{-1}(p)+|d|/h)\), by the monotone likelihood
ratio. As a function of \(p\) this upper bound has derivative
at most 1 for \(p\ge1/2\). Consequently
\[
 1-P_i(rt)+2\beta_i\ge
    \bar\Phi\!\left(\operatorname{dist}(t,E)/\lambda\right)+2\beta_* .
\]
Apply this in the window \(B(q+\cdot)\) with \(t=q/r+X\),
\(X\) standard normal. The actual label is \(B(q+X)\) and
the conditional scores there are \(P_i(q+rX)\). The price is
charged to that **same** label. Thus, for every \(b\in\mathbb R\),
\[
 \int \bar\Phi\!\left(\operatorname{dist}(t,E)/\lambda\right)
                    \phi(t-b)\,dt
 \le N_T-2\beta_*\le 3N_T-2\alpha/\pi-(1-r)/3 .                \tag{SX10}
\]
Equivalently one can work with the set \(rE\) in source
coordinates, noise width \(h\) and integration density of
standard deviation \(r\).

### Sharp interpolation on a segment between ties

There is a stronger test when the point lies **between**
two top ties. It works in any dimension. Let the endpoints
be at distance \(2a\lambda\) apart, \(a>0\), and parameterize
the segment in units of \(\lambda\) by \(-a\le u\le a\)
about the midpoint. For \(p\in[1/2,1)\) define \(c=c(a,p)\)
by
\[
        L_a(c)=p,\qquad L_u(c)=\Phi(c+u)+\Phi(c-u)-1 .
\]
If a label has raw probability at most \(p\) at both ends,
its probability at parameter \(u\) is at most \(L_u(c)\).
A centered slab of half-width \(c\) in source noise units
attains all these bounds simultaneously.

Indeed, in the source coordinate along the line, centered at
the source midpoint and scaled by \(h\), the three densities
are \(f_v(z)=\phi(z-v)\) for \(v=-a,u,a\). Other coordinates
have a common independent law. For \(|u|<a\) choose positive
\(b_-,b_+\) so that
\[
              b_-f_{-a}(z)+b_+f_a(z)=f_u(z)
                  \quad\text{at }z=\pm c .
\]
After division by \(f_u\) the coefficients of the two
exponentials are positive since their exponents have opposite
signs. Explicitly the ratio is
\[
 \frac{\sinh((a-u)c)e^{-(a+u)z}
          +\sinh((a+u)c)e^{(a-u)z}}{\sinh(2ac)} .
\]
It is strictly convex, below 1 between the two roots and
above 1 outside. Integrate the difference of the label and
the slab against \(f_u-b_-f_{-a}-b_+f_a\) to prove the claim.
The endpoints themselves need no interpolation.

Here \(c\ge a\), since \(L_a(a)<1/2\). Differentiating gives
\[
 \frac{dL_u(c(a,p))}{dp}
   =e^{(a^2-u^2)/2}\frac{\cosh(cu)}{\cosh(ca)}
   \le 2e^{(a-|u|)((a+|u|)/2-c)}\le2 .
\]
Use \(p=(1+\beta_i-\beta_*)/2\) as in (SX10). The span
is below 1 for the prices considered here. For any point
\(t\) of the segment,
\[
 1-P_i(rt)+2\beta_i
 \ge 1-L_u(c(a,1/2))+2\beta_*+(\beta_i-\beta_*)
 \ge 2\bar\Phi(c(a,1/2))+2\beta_*+(\beta_i-\beta_*) .
\]
The bound at the midpoint applies throughout the segment
because \(L_u\) is largest at \(u=0\). Since \(L_a(c)\)
decreases with \(a\), the cost \(2\bar\Phi(c(a,1/2))\)
decreases with the length. One can use the best available
pointwise bound. The charges from different segments cannot
be added on their overlap.

### The chain forced by one distant switch

Suppose there is a switch at or beyond 5. Write \(s\) for the
right side of the span inequality in (SX1).
For a switch \(y\) with previous switch \(x\) (possibly
\(-\infty\)), the label on \((x,y)\) contributes at least
\(\Phi(ky)+\Phi((ry-x)/h)-1\) at \(y\). Thus
\[
             \Phi(ky)+\Phi((ry-x)/h)\le 3/2+s/2 .
\]
For the first switch at or beyond 5 the same inequality holds
with \(y\) decreased to 5, since both terms increase. For
\(3/2\le y\le5\), this implies
\[
 (y-x)/h\le D,\qquad
 D=\max_{v\in\{3k/2,5k\}}
                [v+\Phi^{-1}(3/2+s/2-\Phi(v))].                 \tag{SX11}
\]
Indeed \(\Phi(v)+\Phi(D-v)\) is smallest at an endpoint
on this segment, by its derivative. Both quantile arguments
are in \((1/2,1)\) on the slabs below. In particular a
previous switch exists. Starting with the last switch below
5, which is at least \(5-hD\), follow the successive switches
backward to the first at or below \(3/2\). This takes finitely
many steps by local finiteness. We obtain a chain of full gaps
of length at most \(hD\), spanning at least \(3.5-hD\).

### The Gaussian cost of a chain

Apply the segment test on each of the full gaps, ignoring
the nonnegative price surplus. Their lengths in units of
\(\lambda\) are at most \(rD\). Center the translated
standard Gaussian at the midpoint of the entire chain. As
in (SX10), the following cost cannot exceed \(N_T-2\beta_*\):
\[
        2\bar\Phi(c(rD/2,1/2))\,
           [2\Phi((3.5-hD)/2)-1] .                            \tag{SX12}
\]
Indeed the chain has at least the displayed Gaussian mass.
Off the chain the cost above \(2\beta_*\) is nonnegative.

It remains to check that (SX12) exceeds the cap in (SX10).
If \(h\le 1/2500\) the earlier exclusion already applies.
Otherwise \(1/5000<k<.231\). The directed checker uses 684
consecutive intervals \([l,u]\) in \(k\). Compute
\(r_-=(1-u^2)/(1+u^2)\), \(r_+=(1-l^2)/(1+l^2)\),
\(h_+=2u/(1+u^2)\). For both \(s\) and the cap use upper
bounds with \(N_T\) evaluated at \(r_-\), the subtracted
angle and \(1-r\) evaluated at \(r_+\), and the exponential
evaluated at \(r_-\). In (SX11) enlarge the segment to
\([3l/2,5u]\) with this same upper span, obtaining \(D_+\).
The inequality at both endpoints suffices throughout, since
\(\Phi(v)+\Phi(D_+-v)\) is unimodal. In (SX12) use \(h_+ D_+\)
for the maximum physical gap and \(r_+D_+/2\) for the upper
half-length in noise units. Bisection proposes an upper bound
on \(c\), verified by substitution into \(L_a\).
The gap length bound is below .737 and the minimum excess
of (SX12) over the cap in (SX10) is above .0027. This contradiction
and reflection prove confinement.

### A closed finite-dimensional obstruction

Suppose such scalar profiles remain. In the compact band
\[
           .899\le r\le\sqrt{1-1/6250000}
\]
one can parameterize them by a finite union of compact sets
of ordered wall positions, prices and rates. To include
limits allow coincident positions, with zero length intervals
ignored. For the switch count use the uniform integer ceiling
of (SX6) with \(L=5,\ \lambda=1/2500\). There is no need to
impose strict mass inequalities in this compact reduction.
Each label has an incident switch \(a\in[-5,5]\), hence
\[
        \max_{|t|\le5} P_i(t)\ge 1/3+\beta_i>1/4 .
\]
The last comparison follows from (SX1) and
\(\alpha/(2\pi)<1/12\) on this band. Retain the closed
condition with right side \(1/4\). It passes to the limit
and rules out loss of a label. Indeed scores depend
continuously on the endpoints and parameters, uniformly on
compact sets, by the Gaussian interval formula. The winner
condition can be imposed by the vanishing integral of the
nonnegative difference of the maximum adjusted score and
the assigned adjusted score. This is continuous even at
collapsed intervals by dominated convergence. The energy
floor is closed at each translate and remains closed after
intersection over all translates. The parameters for (SX1)
are bounded and closed. This proves compactness.

This reduction alone does not exclude a finite repeated
word. The count from interpolation is large. An actual search
can cut a proposed chain at **any** place using (SX10) and
the segment test on each gap before branching on further labels.

## A test on the actual planar interface

The lower bound (SX10) has a stronger form before passing
to a scalar profile. For any actual balanced planar maximizer
\(A\), let \(E_A\) be the closed set where the top adjusted
score is tied. Write \(M_i(q)=\Pr(A(q+X)=i)\), with \(X\)
standard planar Gaussian. Then for **every** \(b\in\mathbb R^2\)
and \(0<r<1\),
\[
 \begin{split}
 \mathbb E\,\bar\Phi\!\left(
      \operatorname{dist}(b+X,E_A)/\lambda\right)
 +\tfrac32\sum_i(\beta_i-\beta_*)M_i(rb)
 +\sum_{n\ge1}|M(r^n b)-M(r^{n+1}b)|^2
 \le 1-S_r(A)-2\beta_* .                                      \tag{SX13}
 \end{split}
\]
Indeed the likelihood ratio proof of (SX10) applies to
shifts in the plane by projecting along the shift direction.
The raw score at \(rt\) for label \(i\) is at most
\(\Phi(\operatorname{dist}(t,E_A)/\lambda)+(\beta_i-\beta_*)/2\),
where the raw score here means convolution of the assignment
at width \(h\) centered at \(rt\). Integrate at \(t=b+X\)
with label \(A(rb+X)\). On adding twice the price the
surviving price term is \(2\beta_*+3(\beta_i-\beta_*)/2\).
Use [TD1](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-unique-balancing-translation)
from \(rb\) inward and telescope to zero. For a scalar
profile satisfying (SX2) take its own mass map, its switches
and scalar \(X\). The right side then becomes
\(1-\mathscr F(B)-2\beta_*\), since its unshifted masses
need not be balanced. The telescope uses the stationary
winner inequality alone.

For a balanced planar maximizer at \(b=0\) the upper bound
on the distance term alone is
\(1-S_r(A)-\beta_*/2\). At every center the term is
\(\int_0^\infty\phi(u)\Pr(\operatorname{dist}(b+X,E_A)
\le\lambda u)\,du\) by Fubini, so the estimate constrains
the whole collection of Gaussian neighborhoods of the
**same** wall set. A universal lower bound on interface neighborhoods
attained by the simplex at even one positive radius would
conflict with the
[translated core examples A3](MANY_SAMPLE_GAUSSIAN_EROSION.md#a3-a-balanced-competitor-improves-the-simplex-at-every-positive-radius).
No such bound enters the comparison.

For \(L>0\) let \(H_L\) be the union of **all** closed
segments of length at most \(L\lambda\) between two points
of \(E_A\), including those of length zero. This set is
closed by compactness of the possible endpoints over a
bounded set. The same proof with the segment test gives
\[
 2\bar\Phi(c(L/2,1/2))\,\gamma_2(H_L-b)
 +\sum_i(\beta_i-\beta_*)M_i(rb)
 +\sum_{n\ge1}|M(r^n b)-M(r^{n+1}b)|^2
 \le 1-S_r(A)-2\beta_* .                                      \tag{SX14}
\]
A segment of zero length uses the tie bound directly.
Off the union, \(1-P_i(rt)+2\beta_i\ge 2\beta_*+(\beta_i-\beta_*)\).
For \(L=1\), \(c(1/2,1/2)<.763\) gives a coefficient above
.445. On \([.899,1)\), (SX1) gives \(N_T-2\beta_*<.314\)
and \(N_T-\beta_*<.266\), verified on the same rate slabs
as (SX5). At \(b=0\) the price sum in (SX14) is
\(-\beta_*\) by balance. Thus **every** maximizer in this
range satisfies
\[
      \sup_b\gamma_2(H_1-b)<.71,\qquad \gamma_2(H_1)<.60 .
\]
These tests need neither the worst-ratio assumption nor a
bound on the number, tags or orientation of the segments.

## Consequences for actual maximizers

By SD5–SD6 a nonempty perfect set away from the origin
in the common support of the three outward limits would
produce a scalar profile satisfying (SX1)–(SX2). For
\(\sqrt{1-1/6250000}\le r<1\) the common support therefore
has no such subset. In particular it has no continuum from
zero to infinity. The separating-curve argument SD1 gives
an exhaustion on which the adjusted-score degree has
absolute value one. This forces a preimage of the adjusted
triple target. It gives no upper bound on the distance to
that preimage. Below this range the remaining obligation
in the scalar reduction is to exclude ordinary profiles
satisfying the separation and confinement bounds,
including finite repeated orders. A degree count still allows
pairs of opposite orientation outside the region of
[central uniqueness UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md).

Run the scalar check from the repository root.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_scalar_exterior_gap.py
~~~

The check covers the rectangles of (SX3)–(SX5), the
finite switch constants, the slabs of (SX10)–(SX12) and
the chord constants in (SX14).
The explicit range above is for degree entry. The
unrestricted simplex interval is recorded separately in
the [coverage ledger](THREE_CELL_COVERAGE.md).
