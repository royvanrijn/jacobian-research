# Scalar profiles at infinity and cancellation at merging walls

A possible failure of the adjusted-score degree argument produces
a stationary one-dimensional profile with a high priced energy
in **every** translate. We prove two restrictions.

1. For \(.899\le r<1\), every pair of adjusted scores separates
   by more than .01 somewhere on \([-4,4]\). This excludes the
   entire fractional alternative, including a shared pair repeated
   on arbitrarily many intervals. It gives an explicit wall count
   for the ordinary alternative.
2. There is a fixed \(r_0<1\) such that **no** full-label
   one-dimensional profile of this kind exists for \(r_0<r<1\).
   This includes arbitrary repeated orders and infinitely many
   walls. The proof uses local limits at switches, with the
   translated energy bound controlling their total disagreement.
   A sum of signed tie equations handles several switches
   collapsing to the same point.

The second result has no numerical endpoint. Neither argument
assumes the near-one simplex theorem. The hypotheses here are
consequences of maximality. They do not include any incoming
approximation to a tripod.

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

## Excluding all scalar profiles near one

Suppose there were examples satisfying (SX1)–(SX2) along
\(r_n\uparrow1\). Use subscripts \(n\), sometimes suppressed,
for their parameters and profiles. By (SX3) each profile
is ordinary. Passing to a subsequence put \(\beta_n/h_n\to b\).
The simplex derivative at zero angle gives \(N_T/h\to3/(2\pi)\).
From (SX1) we have
\[
 b_i\ge-1/(2\pi),\qquad
 \sqrt{2\pi}\operatorname{osc} b\le
 A_*:=\sqrt{2\pi}\,\frac{3}{2\pi}
            \left(\frac32-e^{-.431^2/2}\right)<.705.
\]
At **every** translation \(q\), even varying with \(n\), (SX2)
therefore gives
\[
      1-S_{r_n}(B_n(q+\cdot))
             \le (5/(2\pi)+o(1))h_n .                           \tag{SX7}
\]

### A switch has only one possible local limit

Take any switches \(a_n\) with bounded drift \(k_n a_n\to d_0\)
along a subsequence. Set \(f_n(z)=B_n(a_n+h_nz)\).
Take a local weak-star limit \(f\) with values in \(\Delta_3\).
Writing \(G\) for the standard scalar Gaussian convolution kernel,
the limiting scores are \((G*f)(z-d_0)\), since the standardized
conditional center is \(r_n z-k_n a_n\). Convergence of scores
and their first derivatives is locally uniform by Gaussian
tails, weak-star convergence and equicontinuity. Thus at least
two labels tie for the maximum at 0, and \(f\) is supported on
winners almost everywhere.

Apply (SX7) at \(q=a_n\). Change variables in the two observations
in the translated window to \(h_n u,h_n v\) and divide by \(h_n\).
On every bounded square the density becomes
\(\phi(h_nu)\phi(v-r_nu)\), tending uniformly to \(\phi(0)G(v-u)\).
The products \(f_n(u)\cdot f_n(v)\) converge against the kernel on
that square by uniform approximation with finite sums of products.
Exhaust the plane using nonnegativity. This proves
\[
       \iint G(v-u)(1-f(u)\cdot f(v))\,du\,dv<\infty .
\]
In particular \(1-\max_i (G*f)_i\) is integrable. It is uniformly
Lipschitz, so tends to zero at either end. By continuity a single
label dominates on each sufficiently far tail. The winner
condition then makes each tail pure.

Reflect to have \(d_0\ge0\). Starting at the left pure tail of
label \(i\), let \(a\) be the first point of the essential support
of other material. There is such a point by the tie at zero.
Continuity forces a top tie at \(a\) involving label \(i\).
But its score is at least \(\Phi(d_0)\ge1/2\), just from the
pure left half-line. Thus \(d_0=0\) and this label has no mass
to the right. The other tied label has score \(1/2\), forcing
it to fill the whole right half-line. The tie at 0 gives \(a=0\).

In particular, for any such sequence of switches the local limit
is a single binary step. Its crossing is transverse and the third
score has a strict gap there. On every fixed compact interval
in these coordinates there can be no second switch for large
\(n\), by the uniform score and first derivative convergence.

### No switches can escape the drift test

Every switch \(a\) has another switch, possibly itself,
within \(3h\) of \(ra\) for all sufficiently large \(n\).
Indeed each tied label has raw score at least
\(1/3+\beta_i>1/4\). Both must occur with positive length
in that interval, by the Gaussian tail. If \(|ka|>4\),
iterate this step until the drift magnitude first falls to
at most 4. It does so in finite time since
\[
              |ka'|\le r|ka|+3(1-r).
\]
At the first such step its magnitude is also at least
\(4r-3(1-r)\). If arbitrarily late profiles had such a switch
we would obtain a bounded drift sequence with nonzero limiting
drift, contrary to the preceding classification. It follows
that all switches have \(|ka|\le4\) eventually, and in fact
\(\sup_a |ka|\to0\) by the same subsequence argument.
Each profile then has finitely many switches by local finiteness.
The minimum separation of distinct switches divided by \(h\)
tends to infinity, again by the single-step limit.

At most two switches can lie in any unit interval for large
\(n\), uniformly over its location. Otherwise use (SX7)
at the midpoint of three switches' enclosing unit interval.
After passing to limits of their three relative locations \(x_j\)
in \([-1/2,1/2]\), integrate first over disjoint squares of
fixed noise radius around each switch. As in the previous
limit the normalized contribution from a step at relative
location \(x\), upon sending the noise radius to infinity, is
\[
      2\phi(x)\int_0^\infty z\phi(z)\,dz
                       =e^{-x^2/2}/\pi .
\]
The three contributions exceed \(5/(2\pi)\) since
\(3e^{-1/8}>5/2\). This contradicts (SX7).

### Sum the tie equations before taking the limit

For a group of consecutive switches \(a_j\) let
\(d_j=e_{\ell_{j-1}}-e_{\ell_j}\) be the successive label
differences from left to right. Assume a bounded number
of switches in the group and separation by a fixed positive
physical distance from all outside switches. Extend the
outer labels constantly at the two ends of the group to
obtain a step profile \(B^*\). At these switches the change
of actual scores costs \(O(e^{-c/h^2})\) for some \(c>0\),
since \(\sup_j|ka_j|\to0\). This bound uses only the Gaussian
tail to the nearest outside change.

At zero drift the smoothed contrast at \(a_j\) equals
\[
 d_j\cdot\mathbb E B^*(a_j+h Z)
 = \sum_{l<j} d_j\cdot d_l\,\overline\Phi((a_j-a_l)/h)
    -\sum_{l>j}d_j\cdot d_l\,\overline\Phi((a_l-a_j)/h),
\]
where \(\overline\Phi=1-\Phi\). This follows by smoothing
each jump, with zero own contrast at the midpoint. The sum
over \(j\) is exactly zero. To restore the drift, replace
\(Z\) by \(Z-ka_j\). Differentiating with respect to the
subtracted shift gives \(2\phi(0)+o(1)\) uniformly along
that shift, since every other jump is at diverging noise
distance and the group size is bounded. The actual ties give
\[
 \beta_{\rm left}-\beta_{\rm right}
     =\sum_j (2\phi(0)+o(1)) k a_j+O(e^{-c/h^2}).                 \tag{SX8}
\]
This cancellation permits interactions much larger than \(h\)
between switches of the group.

Apply (SX8) first to any one switch together with a neighbor
within \(1/4\), if present. There is at most one such neighbor
and every outside switch is at distance at least \(1/4\) from
the group, by the unit-interval bound. An unbounded sequence
of switch positions would have the same sign throughout each
such group, with the right side divided by \(h\) unbounded
in magnitude because \(k/h\to1/2\). This contradicts (SX1).
Hence **all** switches stay in a fixed compact interval and
their total number is bounded.

### The remaining finite orders

Pass to a fixed number \(m\) of switches with a fixed word,
and limiting locations \(x_1\le\cdots\le x_m\), counted with
multiplicity. Each maximal consecutive block of \(l\) equal
limits \(x\) satisfies
\[
               l x=\sqrt{2\pi}(b_{\rm left}-b_{\rm right})
\]
by (SX8). Thus the positive locations have total at most
\(A_*\), by telescoping over the positive blocks. The same
holds for the absolute values of the negative locations.
Consequently \(\sum x_j^2\le2A_*^2<1\). The disjoint square
argument at \(q=0\) gives
\[
 \liminf_n\frac{1-S_{r_n}(B_n)}{h_n}
      \ge \pi^{-1}\sum_{j=1}^m e^{-x_j^2/2}
      \ge (m-A_*^2)/\pi .
\]
Even coincident limiting locations make separate contributions.
For \(m\ge3\) this contradicts (SX7).

With all labels present the only remaining order has two
switches and three distinct labels. By the
[ordered quantile convexity OS1–OS2](THREE_CELL_ORDERED_STRIP_EXTERIOR_EXCLUSION.md#convexity-in-the-ordered-boundary-quantiles),
stationarity makes its priced energy no greater than the
stability of the same order with equal masses. For that fixed
balanced order, the two distinct switches at
\(\pm\Phi^{-1}(2/3)\) give normalized disagreement with
liminf at least \(2e^{-.431^2/2}/\pi>3/(2\pi)\), by the same
two-square lower bound. This contradicts (SX2) even if the
middle interval of the original profiles tends to zero.
The sequence is impossible.

## Consequences for actual maximizers

By SD5–SD6 a nonempty perfect set away from the origin
in the common support of the three outward limits would
produce a scalar profile satisfying (SX1)–(SX2). Near one
the common support therefore has no such subset. In
particular it has no continuum from zero to infinity.
The separating-curve argument SD1 gives an exhaustion on
which the adjusted-score degree has absolute value one.
This forces a preimage of the adjusted triple target.
It gives no upper bound on the distance to that preimage.
Away from this qualitative range the sharp remaining
obligation in the scalar reduction is to exclude ordinary
profiles satisfying the explicit separation and count
bounds, including repeated orders. A degree count still
allows pairs of opposite orientation outside the region
of [central uniqueness UC1](THREE_CELL_UNIQUE_CENTRAL_PREIMAGE.md).

Run the scalar check from the repository root.

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_scalar_exterior_gap.py
~~~

The check concerns the constants and (SX3)–(SX5). The
compactness argument does not give a computational upper
anchor for the global comparison.
