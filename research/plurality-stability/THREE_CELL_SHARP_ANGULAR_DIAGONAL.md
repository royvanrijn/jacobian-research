# Sharp angular diagonal and radial compression through correlation 0.95

The exact angular diagonal loss per unit of squared width deviation is minimized by widths \((0,1/2,1/2)\), up to label permutations. The minimizing widths are independent of radius and correlation. This gives a scalar diagonal weight for every radius and every positive correlation. With this weight, a directed radial comparison retains two scalar coordinates through \(0.91\) and four through \(0.95\). The radial comparison leaves angular variances and the deviation from the sharp diagonal available for use on these coordinates.

A single fixed pair on \([.88,.95]\), its directed joint moment
domain, and the rank-one obstruction for the exact sharp diagonal
at \(.95\) are recorded in the
[high-rate fixed-pair comparison](THREE_CELL_HIGH_ALIGNED_HERMITE.md).

[Exact diagonal and radial variance (DV1)–(DV3)](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md)
· [Sharp circular first harmonic (JA7)](THREE_CELL_JOINT_ANGULAR_ENVELOPE.md#sharp-circular-mass-penalty-for-the-first-moment)
· [Circular comparison, Heilman, Lemma 6.1](https://www.stevenheilman.org/~heilman/papers/corthreev3.pdf#page=30)

## A sharp comparison for increasing convex angular kernels

Let \(b=(1,1,1)/3\), \(B(p)=|p-b|^2\), and \(p^\dagger=(0,1/2,1/2)\), so \(B(p^\dagger)=1/6\). Use \(u\in[0,1/2]\) for angular distance in turns, with uniform probability measure \(d\omega(u)=2\,du\). The gain in same-arc overlap over the equal widths, at fixed separation \(u\), is

\[
 G_p(u)=\sum_{i=1}^3[(p_i-u)_++(p_i+u-1)_+]-3(1/3-u)_+ .
\]

An arc of width \(p_i\) overlaps its translate in the two terms shown. The reference gain is \(G_\dagger(u)=u\) up to \(1/3\), and \(G_\dagger(u)=1-2u\) after \(1/3\). For any finite nondecreasing convex \(k\) on \([-1,1]\),

\[
 \int G_p(u)\,k(\cos(2\pi u))\,d\omega(u)
 \ \le\ 6B(p)\int G_\dagger(u)\,k(\cos(2\pi u))\,d\omega(u).
 \tag{SD1}
\]

Here \(p=b\) gives equality directly. For \(p\ne b\), define \(H=G_p/B(p)-6G_\dagger\). Integration against \(1\) gives \(\int H\,d\omega=0\) because the uniform-shift average of one overlap is \(p_i^2\). Integration against \(c(u)=\cos(2\pi u)\) gives \(\int H c\,d\omega\le0\) by (JA7). Indeed the first cosine moment of an arc overlap is \(\sin^2(\pi p_i)/\pi^2\), and (JA7) is sharp at \(p^\dagger\).

If all \(p_i\le1/2\), the sign of \(H\) is determined by the ratio \(G_p/G_\dagger\) and the threshold \(6B(p)\). On \(0<u\le1/3\) the ratio is nondecreasing, since

\[
 \frac{G_p(u)}u
 =\sum_i[(1-p_i/u)_++(1-(1-p_i)/u)_+].
\]

On \(1/3\le u<1/2\) it is nonincreasing, since the ratio is the sum of \(\frac12(1-(1/2-p_i)/(1/2-u))_+\). Thus the positive set of \(H\) is an interval. If it has positive measure, take the chord \(L\) of \(k\) at the cosine values of the two ends of that interval. Convexity gives \(H(k(c)-L(c))\le0\) on the whole half-circle, and the slope of \(L\) is nonnegative. It follows that \(\int Hk(c)\le\int HL(c)\le0\). If the positive set has measure zero, \(\int H=0\) gives the result directly.

If \(p_3>1/2\) and the other widths are at most \(1/3\), only \(p_3\) enters the overlap on \(1/3\le u<1/2\). Put \(a=p_3-1/2>0\) and \(v=1/2-u\). The ratio on this interval is \((v+a+(a-v)_+)/(2v)\), which increases with \(u\). The sign test below \(1/3\) is unchanged. Hence \(H\) is nonpositive up to a crossing and nonnegative after it, with zero mean. Subtract the value of \(k(c(u))\) at the crossing to conclude.

In the last case write \(p=(p_1,p_2,p_3)\) with \(p_2>1/3\) and \(p_3>1/2\), and let \(q=(p_1,1/2-p_1,1/2)\). The pair \(p_2,p_3\) spreads the pair \(q_2,q_3\) at the same sum, so \(G_p-G_q\ge0\) by convexity of the overlap as a function of width. This difference is zero for \(u\le1/3\), where all four widths of the two pairs lie in \([1/3,2/3]\), and the overlap is linear on that range. Its integral against \(k(c)\) is therefore at most \(k(-1/2)(B(p)-B(q))\). The probability measure \(6G_\dagger\,d\omega\) has cosine mean \(-3/(2\pi^2)>-1/2\), so Jensen's inequality gives \(6\int G_\dagger k(c)\,d\omega\ge k(-1/2)\). Apply the first case to \(q\) and add the two comparisons.

For strictly increasing strictly convex \(k\), the inequality is strict except at \(b\) and permutations of \(p^\dagger\). In the first case (JA7) is strict away from these widths and the chord has positive slope. In the second case the zero-mean functions with one crossing have strict comparison unless \(H=0\) almost everywhere, which is impossible since \(G_p(1/2)=2p_3-1>0\). The last case has a strict Jensen comparison to \(k(-1/2)\) and \(B(p)>B(q)\).

## The sharp Gaussian row increases with radius

Use \(x=r^2t/(1-r^2)\) and the angular kernel \(K_x\) of (DV1), which is a positive mixture of \(e^{a c}\), \(a\ge0\). It is increasing and convex in \(c\), strictly for \(x>0\). Since \(g_x(p)=\int G_p K_x(c)\,d\omega\), (SD1) gives

\[
 \mathscr D_r(t,p)\ge D_*(x)|p-b|^2,\qquad
 D_*(x)=1-6\int G_\dagger(u)K_x(\cos(2\pi u))\,d\omega(u).
 \tag{SD2}
\]

This coefficient is sharp for each \(x\). It increases from zero to one. To see the monotonicity, set \(a=\sqrt{2x}\) and write \(\Theta\in[0,\pi]\) for the absolute angle of \(Z+(a,0)\), with \(Z\) standard Gaussian in two dimensions. The integral is \(\mathbb E[G_\dagger(\Theta/(2\pi))]\). Away from the origin and the axis, the derivative of the absolute angle with respect to the first coordinate equals \(-\sin\Theta/R\), with \(R\) the Euclidean radius. This locally integrable weak derivative can be convolved against the Gaussian. In polar coordinates the factor \(1/R\) cancels the Jacobian. At each \(R\), the sign in the negative derivative of the expectation is the sign of

\[
 \int_0^{2\pi/3}\sin\theta\,e^{aR\cos\theta}\,d\theta
 -2\int_{2\pi/3}^{\pi}\sin\theta\,e^{aR\cos\theta}\,d\theta.
\]

It is positive. Bound the exponential by its value at the split, from below in the first integral and from above in the second. The unweighted difference is \(1/2\). At \(x=0\) the angle is uniform, and as \(x\to\infty\) the angle converges to zero almost surely under the same Gaussian draw. These limits give the two endpoint values.

## An additional loss away from the minimizing widths

The sharp row leaves a pointwise reserve if the first harmonic penalty
is strictly above its minimum. Let \(m_x=K'_x(-1)\). The kernel
\(K_x(c)-m_xc\) is nondecreasing and convex. Applying (SD1) to it yields

\[
 \mathscr D_r(t,p)-D_*(x)B(p)
 \ge \frac{m_x}{\pi^2}
       \left[\frac94-\sum_i\sin^2(\pi p_i)-\frac32B(p)\right].
 \tag{SD4}
\]

The factor in brackets is nonnegative by (JA7). For widths at most
\(1/2\), the slope of the chord used in (SD1) can replace \(m_x\).
That slope incorporates the two crossings of the normalized overlap
difference. Either comparison accounts for part of the exact
diagonal reserve in (RS1).

## Directed radial compression with the sharp row

For \(r\in[\ell,u]\), define a lower step weight \(d_\ell(t)\) for \(D_*(\ell^2 t/(1-\ell^2))\). On each positive \(x\)-interval use the value of the degree-200 diagonal sum at its left endpoint, rounded down, and use the same rule for the unbounded last interval. This is valid by monotonicity of the **full** row and nonnegativity of the individual diagonal losses (DV7). At \(x<1/50\) use \((13/50)\sqrt{x}\); the degree-one loss alone gives \(3e^{-x}\sqrt{x}/(2\pi^{3/2})\).

For each \(n\ge1\), the coefficient multiplying \(a_n(x)=e^{-x}(2\sqrt{x})^n\Gamma(1+n/2)/n!\) in \(D_*\) is

\[
 \frac1{\pi^2}
 \sum_{\substack{1\le m\le n\\m\equiv n\ (2)}}
 \frac{2^{1-n}\binom{n}{(n-m)/2}}{m^2}
 \left(\frac{27}2 1_{3\nmid m}-12\,1_{2\nmid m}\right).
\]

This is the loss at \(p^\dagger\) normalized by \(B(p^\dagger)\). The checker computes these sums rationally and checks their signs for the retained terms. It computes the \(a_n\) by the recurrence \(a_{n+2}=2x\,a_n/(n+1)\).

Let \(Q_r\) be the entire positive radial energy of (RS1). For each rate slab the verifier proves

\[
 Q_r\le c\int d_\ell(t)|p(t)-b|^2\,d\nu(t)
       +\sum_{h=1}^j\tau_h\left|\int\varphi_h(t)(p(t)-b)\,d\nu(t)\right|^2 ,
 \qquad c<1.                                                    \tag{SD3}
\]

Here \(j\) counts scalar probes, each with a two-dimensional centered label moment. On each slab let \(y_h\) be the coefficient vector of \(\varphi_h\) in the upper-rate basis \(u^mL_m(t)\). Balance permits centering every basis function against \(d\nu/d_\ell\). Form its exact centered Gram matrix \(G\). Each matrix entry uses only half-integer moments of \(e^{-t}\) on the known step intervals. The verifier checks

\[
 P=I-\sum_h\tau_h y_hy_h^{\mathsf T}\succ0,\qquad
 kP^{-1}-G\succ0 .
\]

For each label the first \(J\) radial moments then satisfy the quadratic estimate with coefficient \(k\) by Cauchy–Schwarz in \(L^2(d_\ell\,d\nu)\), as in (RP1). Decreasing the correlation reduces the undiscounted radial energy. Add the weighted radial tail (DV5), using the explicit supremum of \(\min(\sqrt t,1)/d_\ell(t)\) over the same step intervals.

| Rate slab | Laguerre degree \(J\) | Probes \(j\) | \(c\) |
| --- | ---: | ---: | ---: |
| \([.80,.82]\) | 32 | 1 | .756 |
| \([.82,.835]\) | 32 | 1 | .785 |
| \([.835,.85]\) | 32 | 1 | .822 |
| \([.85,.87]\) | 32 | 1 | .879 |
| \([.87,.89]\) | 32 | 1 | .936 |
| \([.89,.91]\) | 52 | 1 | .983 |
| \([.91,.925]\) | 52 | 2 | .825 |
| \([.925,.94]\) | 52 | 2 | .905 |
| \([.94,.95]\) | 52 | 2 | .994 |

The optional replay with the fixed probe of (RP1) on \([.80,.82]\) gives \(c=.759\), \(\tau=.8\). It preserves the same two radial coordinates and their exact hexagonal feasible domain. The sharp weight is larger than the previous step weight, so comparing only the scalar coefficients does not compare the two integrated support costs pointwise.

In particular, at every rate in the table, a nonconstant balanced width profile with all indicated probe moments zero has strictly negative aligned gain. Away from this zero-moment slice, the remaining task is to verify the sign with the nonzero moment terms. Equations (SD2)–(SD3) leave the angular variance terms of (RS1) intact.

At the single rates \(7/8\) and \(9/10\), a degree-48 radial
head improves the rank-one coefficients to \(c=0.8509\),
\(\tau=0.6187\) and \(c=0.9101\), \(\tau=0.6214\),
respectively. The stored probe directions are physical
Laguerre polynomials at these rates. Their directed moment
caps are \([-0.2326,0.3044]\) at \(7/8\) and
\([-0.2123,0.3076]\) at \(9/10\). Together with balance these
caps enclose the moment hexagons needed by the angular price
checker. The endpoint angular covers at those rates remain open.

## Annulus-dependent weights in the radial bound

A separate coefficient on each radial interval can preserve the
diagonal reserve in the radii where the priced profile deviates
most. Write \(\mathcal L(t)=(u^j L_j(t))_{j=1}^J\) and fix any vector
\(b_L\), for example the mean of \(\mathcal L\) in \(d\nu/d_\ell\).
On disjoint intervals \(I_a\) covering the radial axis set

\[
 G_a=\int_{I_a}
       \frac{(\mathcal L-b_L)(\mathcal L-b_L)^{\mathsf T}}{d_\ell}
       \,d\nu .
\]

Given positive numbers \(v_a\), the condition
\(\sum_a v_aG_a\preceq P^{-1}\) is affine in the reciprocals \(v_a\)
of the proposed radial coefficients. Weighted Cauchy–Schwarz
with weight \(d_\ell/v_a\) on \(I_a\) gives the finite radial
bound with that weight. Balance removes \(b_L\). If the weight
is fixed, recomputing the center against its own reciprocal
measure can only decrease the Gram matrix. Let
\(\epsilon\) bound the tail coefficient relative to the original
weight \(d_\ell\) as in (SD3). Adding that tail gives

\[
 Q_r\le
 \sum_a(v_a^{-1}+\epsilon)\int_{I_a}d_\ell|p-b|^2\,d\nu
       +\sum_h\tau_h|\beta_h|^2.                                 \tag{SD5}
\]

The same priced angular comparison (RP5) can use this weighted
integrand. Optimizing \(v_a\) jointly with the prices is convex
on the positive vectors satisfying the Gram constraint: each
term \(v_a^{-1}\) is convex, and its coefficient at each trial
width is nonnegative. Taking the maximum over the simplex and
integrating preserve convexity.

At \(r=167/200\) the directed example uses 13 intervals and the
probe \(\mathrm{DIRECTION}_{835}\) from (HRP1). It verifies
\(\tau=33/50\) and every \(v_a^{-1}+\epsilon<1\). With this
nonuniform row, a floating-point support fit near moment
\((0.30,0.018)\) changed from \(+0.0054\) with the uniform
\(0.7839\) coefficient to \(-0.01149\). The replay certifies the
radial bound. The fitted angular support at this moment remains
a numerical test.

[Rank-one radial comparison (RP1)](THREE_CELL_RADIAL_ANGULAR_PRICES.md#two-radial-moment-coordinates)
· [Previous transported comparison (HRP1)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md)
· [Directed checker](check_three_cell_sharp_angular_diagonal.py)
· [Exact probe coefficients](three_cell_sharp_angular_diagonal.json)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_sharp_angular_diagonal.py
~~~

## Sharp radial transport from \(0.850\) to \(0.900\)

For \(s=0.875,0.900\), use the fixed physical probe
\[
  \varphi_s(t)=\sum_{j=1}^{48} y_{s,j}s^j L_j(t),\qquad
  \beta_s=\int\varphi_s(t)(p(t)-b)\,d\nu(t),
\]
with dyadic vectors from the verified sharp point witnesses. On each
slab \([\ell,u]\), let \(w_\ell(t)\) be the fine lower diagonal row in
(SD3), and set \(E_\ell=\int w_\ell|p-b|^2\,d\nu\). In the
upper-rate Laguerre basis the fixed physical probe has vector
\(v_j=y_{s,j}(s/u)^j\). This formula also applies when the reference
rate exceeds \(u\). The directed finite-head test certifies
\(P=I-\tau vv^{\mathsf T}\succ0\) and \(kP^{-1}-G\succ0\), where \(G\)
is the balance-centered Gram in the reciprocal weight
\(w_\ell^{-1}d\nu\). All radial Hermite squares are nonnegative, so
replacing each power \(r^{2j}\) by \(u^{2j}\) bounds the head
throughout the slab. The complete radial tail costs at most
\(\epsilon E_\ell\) by (DV5). Thus for every \(r\in[\ell,u]\),
\[
  Q_r\le c E_\ell+\tau|\beta_s|^2,\qquad c=k+\epsilon .
\]

| Slab | Probe rate \(s\) | \(\tau\) | \(k\) | Tail cap \(\epsilon\) | Total \(c\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| \([.850,.855]\) | .875 | .6187 | .8311 | .0000033 | .8311033 |
| \([.855,.860]\) | .875 | .6130 | .8388 | .0000057 | .8388057 |
| \([.860,.865]\) | .875 | .6156 | .8444 | .0000100 | .8444100 |
| \([.865,.870]\) | .875 | .6173 | .8503 | .0000176 | .8503176 |
| \([.870,.875]\) | .875 | .6272 | .8590 | .0000309 | .8590309 |
| \([.875,.880]\) | .900 | .6364 | .8916 | .0000543 | .8916543 |
| \([.880,.885]\) | .900 | .6352 | .8975 | .0000953 | .8975953 |
| \([.885,.890]\) | .900 | .6322 | .9036 | .0001669 | .9037669 |
| \([.890,.895]\) | .900 | .6269 | .9099 | .0002917 | .9101917 |
| \([.895,.900]\) | .900 | .6341 | .9189 | .0005091 | .9194091 |

The same Gram yields the (RC3) overlap on the two transition slabs.
An adverse profile satisfies \(|\beta_{850}|>.816|\beta_{875}|\)
on \([.850,.855]\) and \(|\beta_{875}|>.594|\beta_{900}|\)
on \([.875,.880]\) when its right probe moment is nonzero.
The transfer follows by using the orthogonal residual after
projection onto the right representer together with
\(E_\ell\le\tau|\beta_s|^2/(1-c)\).


The upper side of the same (RC3) residual estimate gives
\(|\beta_{850}|<1.03|\beta_{875}|\) for an adverse profile with
nonzero right moment throughout \([.850,.855]\).
Transport the old row based at \(.835\) and its D850 probe to
this slab. With degree 40, \(c=.929,\tau=.74,k=.9285\), the
existing D850 relative price gives \(X_r\le-.05|\beta_{850}|^2\)
for \(|\beta_{850}|\le.0095\), verified on all five .001 slabs.
Since \(1.03\cdot.0092<.0095\), a nonconstant adverse profile
cannot have \(0<|\beta_{875}|\le.0092\).
A zero old moment in this ball is also strict by the old
radial bound. A zero new moment is strict by the new radial
bound.

At \(r=.850\) the directed relative witness gives
\(X_{.850}<-.168|\beta_{850}|^2\) for \(0<|\beta_{850}|\le.008\).
It uses the transported row from .835, the degree-32 radial
comparison with \(k=.9055,c=.906,\tau=.68\), and the .850 phase witness.
If the new moment exceeds .0092, the projected floor
\(.816\cdot.0092=.0075072\) gives a left endpoint reserve exceeding
\(9.4\cdot10^{-6}\) through that local radius. The existing .850
endpoint comparisons supply the same reserve when the old moment
exceeds .008. The directed curvature cap is \(S_r''(T)<3\) for
\(r\le.855\). With reserves \(9.4\cdot10^{-6}\) at both endpoints,
(RC4) then gives a positive chord surplus \(10^{-7}\).
The directed D875 endpoint comparison supplies the
\(9.4\cdot10^{-6}\) reserve at \(.855\) for
\(|\beta_{875}|>.0092\). The same endpoint comparison method
joins the next slab through \(.860\).
[Complete D875 endpoint covers and chords](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#d875-endpoint-covers-through-0865)

[Directed transported-slab checker](check_three_cell_high_rate_radial_transport.py)
· [Endpoint reserves and probe transfer (RC3)–(RC4)](THREE_CELL_RADIAL_ANGULAR_CHORDS.md#continuous-comparison-through-085-with-the-third-probe)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_high_rate_radial_transport.py

### Two radial probes at \(r=0.90\)

At \(r=9/10\), retain D900 and the second dyadic degree-48 probe
in the same Laguerre basis. The directed Gram verifies (SD3) with
the fine sharp row, \(k=.76837\), tail cap \(.000495\), and
\[
  Q_{9/10}\le .768865\,E_{9/10}
       +.68|\beta_1|^2+.20|\beta_2|^2.
\]
The two moments use the same balanced profile and centered label
plane. Retaining both lowers the coefficient of the width energy
from \(.9101\) for the corresponding rank-one point comparison.
The sign of the angular price bound still requires a joint cover
in the four moment coordinates.

[Directed two-probe Gram](check_three_cell_high_rate_radial_transport.py)
· [Dyadic second direction](three_cell_sharp_angular_diagonal.json)

### Keeping D875 above \(0.875\)

The original D875 physical probe also gives directed rank-one
comparisons on the five slabs from \(.875\) to \(.900\).
This permits a fixed probe across the slab \([.875,.880]\)
and delays the transition to D900 when advantageous. In
particular, the adverse energy bound \(\tau/(1-c)\) on that
first slab is below \(5.470\) with D875 and above \(5.87\)
with the stated D900 coefficients.

| Rate slab | \(\tau\) | \(c\) |
| --- | ---: | ---: |
| \([.875,.880]\) | .6746 | .87665418 |
| \([.880,.885]\) | .735 | .894085149 |
| \([.885,.890]\) | .8148 | .911236737 |
| \([.890,.895]\) | .9252 | .928071594 |
| \([.895,.900]\) | 1.0895 | .944558987 |

The finite coefficient and absolute radial tail cap for
each slab are in the exact input. The angular comparison
still requires the endpoint prices and the relative region.

[Directed D875 transport](check_three_cell_high_rate_radial_transport.py)
· [Exact slab inputs](three_cell_sharp_angular_diagonal.json)

### A two-probe angular comparison at \(0.90\)

For the two physical probes at \(r=9/10\), write each
centered label vector as \(\beta_j=(x_j,y_j-x_j,-y_j)\).
The following box was selected from a difficult sample of
the angular price optimization. Each of the four coordinates
has half-width \(1011/100000\) around its own center.

| Coordinate | Center |
| --- | ---: |
| \(x_1\) | \(29598001/125000000\) |
| \(y_1\) | \(165768159/10^9\) |
| \(x_2\) | \(101775203/10^9\) |
| \(y_2\) | \(94776117/10^9\) |

An annular weight and two moment prices retain both probes
in (RP5). The label-specific radial response polynomial
has dyadic coefficients obtained by summing the products of
the two dyadic probe vectors with their two label prices.
Use this combined polynomial in the radial secants and in
the Gaussian tail of the support integral. The resulting
bound is convex in the four moment coordinates. The
checker verifies it at the vertices of the full box and
gives \(X_{9/10}<-3\cdot10^{-6}\) throughout.
It checks the weighted degree-48 radial Gram for this same
annular weight, with both squared-moment terms retained.

[Directed two-probe angular checker](check_three_cell_radial_angular_d900_two_probe.py)
· [Exact box and prices](three_cell_radial_angular_d900_two_probe.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d900_two_probe.py

### Eliminating a projected D875 box at \(0.880\)

At \(r=22/25\), take the physical D875 probe \(\varphi_1\) and a second
physical probe \(\varphi_2\). Both use the reference rate \(7/8\); the
directed verifier transports their coefficient vectors into the
\(r\)-weighted Laguerre basis. Write
\[
 b_j=\int\varphi_j(t)(p(t)-p_*)\,d\nu(t)=(x_j,y_j-x_j,-y_j).
\]
The usual Gaussian balance condition is included in every priced
comparison. The conclusion holds for every second moment arising from the same
balanced profile.

Fix a rectangle \(B\) for the first two label coordinates \((x_1,y_1)\)
and a desired absolute gain reserve \(\epsilon>0\). For any candidate
profile having gain at least \(-\epsilon\), apply a price using an
annular rank-one radial bound with coefficient \(\tau_1\). Retain a
second-probe price \(q\) while its radial quadratic coefficient is
zero. This gives
\[
 -\epsilon\le X\le
 C(q)+\tau_1|b_1|^2+\eta_1\cdot b_1+\eta_2\cdot b_2.
\]
Use either \(\eta_2=(k,0,0)\), which gives \(kx_2\), or
\(\eta_2=(0,0,-k)\), which gives \(ky_2\). Directed integration gives
an upper enclosure \(C(q)\). The upper bound \(U(q;B)\) for the first
three terms follows by evaluating the convex quadratic at the four
vertices of \(B\).

For each coordinate, positive \(k\) gives the lower bound
\((-\epsilon-U(q;B))/k\), and negative \(k\) gives the upper bound
with the same expression. Intersect the two signed bounds for each
coordinate. This yields a second-moment rectangle \(D(B,\epsilon)\)
for every candidate with gain at least \(-\epsilon\). These
conditional bounds are sharper than projecting the balanced width
simplex alone because the same angular price remains inside the test.

For the separate final price retain the radial correction
\[
 \tau|b_1|^2+\delta|b_2-\alpha b_1|^2,\qquad
 \tau,\delta>0.
\]
If \(u_1,u_2\) are the transported Laguerre probe vectors, its
precision matrix is
\[
 I-\tau u_1u_1^{\mathsf T}
    -\delta(u_2-\alpha u_1)(u_2-\alpha u_1)^{\mathsf T}.
\]
The same exact annular Gram test applies using this positive definite
matrix. The upper angular price includes the original two linear
terms \(\eta_j\cdot b_j\). As the joint quadratic is convex in
\((x_1,y_1,x_2,y_2)\), evaluating all sixteen vertices of
\(B\times D(B,\epsilon)\) suffices. If every vertex bound is below
\(-\epsilon\), no candidate in the projected rectangle \(B\) can
have gain at least \(-\epsilon\).

At \(r=22/25\) the directed proof closes
\[
 \left|(x_1,y_1)-(0.253666667,0.140233332)\right|_\infty
 \le 419/20000
\]
with absolute deficit greater than \(26\cdot10^{-6}\). The calculation uses four signed strip prices and one joint price.


[Directed projected checker](check_three_cell_radial_angular_d875_projected_088.py)
· [Prices, probes and rectangle](three_cell_radial_angular_d875_projected_088.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875_projected_088.py --workers 3

### Eliminating a projected D900 box at \(0.90\)

The signed strip argument also proves absolute deficit
greater than \(26\cdot10^{-6}\) at \(r=9/10\) throughout
the D900 first-moment rectangle centered at
\((29598001/125000000,165768159/10^9)\) with half-width
\(119/20000\) in each of its two coordinates. The second
moment may be any moment of the same balanced profile.

Four signed prices and two rotated two-probe prices
are used. Divide the first-moment rectangle into two
triangles. On each, interpolate the strip intervals
affinely at its vertices as in the seventh D875 slab.
This gives a joint convex hull. Intersect it with each
of the halfspaces \(y_2\le.09\) and \(y_2\ge.09\).
Every vertex of the intersection is a retained vertex or
a crossing of the split plane with an edge. It suffices
to include all crossings of segments between the original
vertex pairs. Each of the two prices bounds its entire
half by the convex quadratic comparison at these points.
The common Gram bounds and all six price constants
are recomputed in directed arithmetic.

The same six prices establish a continuous projected comparison
on \([.8899,.900]\). Its first-moment rectangle is centered at
\((.239,.206)\) and has half-width \(.0086\) in each
coordinate. The second moment remains unrestricted within the
balanced profile. The directed deficit exceeds \(26\cdot10^{-6}\)
throughout this product of a rate interval and a rectangle.

For the direct replay on \([.8899,.8901]\), use the sharp row
at the left endpoint and enclose the radial Gram at the right
endpoint, retaining the physical D900 probes. The angular
Gamma panel masses and polar densities are enclosed uniformly
on the rate interval, including their interior maxima. The
same rectangle at \(.900\) pays a deficit greater than \(.001\).
The simplex curvature cap \(5.25\) gives chord charge
\(.00026777625\) on \([.8899,.900]\), less than the right
reserve after subtracting the common \(26\cdot10^{-6}\).
Therefore the absolute chord preserves the claimed deficit
across the entire rate interval.

[Directed D900 projection](check_three_cell_radial_angular_d900_projected_090.py)
· [Pooled prices and rectangle](three_cell_radial_angular_d900_projected_090.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d900_projected_090.py --workers 4
