# Sharp radial price endpoints and correlation chords through \(41/50\)

Let \(X_r(p)\) denote the exact independently aligned-arc gain over
the simplex for a measurable balanced circular width profile.
Use the same physical Laguerre probe \(\varphi\) and its centered
label moment \(\beta=\int\varphi(t)(p(t)-b)\,d\nu(t)\) as in (RP1).
The sharp diagonal weight in (SD3) and the angular price comparison
(RP5) give
\[
 \begin{array}{c|c|c}
 r & \text{condition} & \text{upper bound for }X_r\\ \hline
 161/200 & |\beta|>3/200 & -17/10^6\\
 81/100  & |\beta|>3/200 & -108/10^7\\
 163/200 & |\beta|>3/200 & -108/10^7\\
 41/50   & |\beta|>3/200 & -108/10^7
 \end{array}                                                       \tag{RC1}
\]
with strict inequalities in the last column. A chord argument
joins these endpoints to the existing comparison at \(401/500\).
The independently aligned-arc gain is strictly negative for every
nonconstant balanced width profile throughout \([401/500,41/50]\).
[Sharp angular diagonal and its radial row (SD1)–(SD3)](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md)
· [Priced comparison (RP5) and prior endpoint](THREE_CELL_RADIAL_ANGULAR_PRICES.md)

## Directed endpoint covers

At each endpoint the compressed radial bound takes the form
\[
 Q_r\le c_r\int d_{\rm sh}(t)|p(t)-b|^2\,d\nu(t)
       +\tau_r|\beta|^2,
 \quad
 c_{161/200}=\frac{7021}{10000},\qquad
 c_{81/100}=\frac{7093}{10000},\qquad
 c_{163/200}=\frac{7209}{10000},\qquad
 c_{41/50}=\frac{7312}{10000}.
\]
For \(J=32\) use the centered Gram in the reciprocal sharp row.
The finite coefficients are \(7019/10000\), \(7091/10000\),
\(7207/10000\), and \(7310/10000\), respectively.
The squared-moment coefficients \(\tau_r\) are \(17/25\), \(17/25\),
\(69/100\), and \(7/10\). The probe has rate parameter \(4/5\). In the \(r\)-weighted
Laguerre basis its vector is therefore obtained by multiplying
coordinate \(j\) by \(((4/5)/r)^j\). Add the complete radial tail
from (DV5), using the reciprocal sharp row as in (SD3).

The stored prices use the full width simplex in (RP5) with \(\zeta=0\),
independent angular prices for the three labels, and the same
positive polar truncation and directed panel support as in (RP8).
The local width guard uses the sharp diagonal row in place of
\(d_*\). The rational ordered polygon is unchanged because the
physical probe is fixed. At \(161/200\) the directed cover has 102
price leaves and eight inner leaves, at \(81/100\) it has 99
price leaves and five inner leaves, at \(163/200\) it has 102
price leaves and 14 inner leaves, and at \(41/50\) it has 128 price
leaves and 18 inner leaves. Every inner leaf lies within the ball
\(|\beta|\le3/200\). The last endpoint refines the diagonal step
row and uses a mesh of width \(1/2500\) in \(\sqrt t\) and a
denominator-216 width grid. Its 30 retained dyadic prices
have a common outer deficit greater than \(1.17\cdot10^{-5}\).

## Correlation interpolation

For fixed \(p\), place the three centered arc fields in the same
plane. Each arc indicator individually is an \(L^2(\gamma_2)\)
function. Its noise stability is a nonnegative Hermite series in
\(r\). Thus the sum \(S_r^{\rm arc}(p)\) is convex for \(r>0\).
The calculation permits overlaps between the three centered arc
fields.

For the simplex, put \(f(x)=\arccos^2(x)\) and use
\(S_r(T)=1/3+3[f(-r)-f(r/2)]/(4\pi^2)\).
For \(x\ge0\), \(f''(x)\ge0\) because
\(\theta\cos\theta\le\sin\theta\) at \(\theta=\arccos x\in[0,\pi/2]\).
The positive contribution from \(f(-r)\) is increasing in \(r\).
Evaluating the resulting upper bound at \(41/50\) gives
\(S_r''(T)<3\) on the full comparison range. For
\(r=(1-\lambda)l+\lambda u\), convexity and interpolation of
the simplex value give
\[
 X_r(p)\le (1-\lambda)X_l(p)+\lambda X_u(p)
          +\frac32(u-l)^2\,\lambda(1-\lambda).                  \tag{RC2}
\]
On the outer moment region \(|\beta|>3/200\), the strict reserve
at \(401/500\) exceeds \(44/10^7\). Apply (RC2) first to
\([401/500,161/200]\), \([161/200,81/100]\),
\([81/100,163/200]\), and \([163/200,41/50]\).
All chord reserves exceed \(10^{-6}\) by (RC1) and the exact
quadratic interpolation check. The relative inner comparison (HRP2) covers all
\(|\beta|\le3/200\) across the chords. It uses the same probe.
[Relative inner comparison (HRP2)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md)

The aligned-arc envelope bounds planar stability by circular
rearrangement. Equal widths give equality only for the regular
simplex, by the equality argument of the complete polar band.
The existing dimension reduction and lifting give the Gaussian
result in each admissible dimension.
[Equality and lifting for the complete polar band](THREE_CELL_COMPLETE_POLAR_BAND_080.md)

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_price_chords.py --workers 6

[Directed endpoint and chord checker](check_three_cell_radial_angular_price_chords.py)
· [Dyadic prices and rational covers](three_cell_radial_angular_price_chords.json.xz)

## Continuous comparison through \(0.835\) with the second probe

Use \(\varphi_{835}\) from (HRP1) on \([0.82,0.835]\), and write
\(\beta_{835}=\int\varphi_{835}(p-b)\,d\nu\).
At the three rates below, the directed outer cover uses (SD5).
Its annular coefficient can depend on the price witness. For
each such coefficient function \(c(t)\), subtract a rational
relative tail bound from \(c(t)\), then check the reciprocal
Gram of the resulting finite-head weight. The checker verifies
every coefficient, step boundary, and positive matrix pivot.
The angular comparison uses the full width simplex and the
same priced harmonic responses as (RP5). The ordered moment
polygon has upper and lower caps \(0.2854\) and \(-0.2369\),
respectively, from the exact tercile comparison for this probe.

| Rate | Cover radius | Outer triangles | Inner triangles | Deficit beyond \(|\beta_{835}|=0.015\) |
| --- | ---: | ---: | ---: | ---: |
| \(0.825\) | \(0.031\) | 126 | 8 | \(6\cdot10^{-6}\) |
| \(0.830\) | \(0.034\) | 105 | 20 | \(11.9\cdot10^{-6}\) |
| \(0.835\) | \(0.034\) | 105 | 17 | \(8.3\cdot10^{-6}\) |

The listed reserves also apply between \(0.015\) and the cover
radius. To see this, hold the core and its weight \(\eta\) in
(RP10) fixed, and multiply the prices \(\gamma,\xi,Z\) by a
common \(k>0\). The response \(L\) scales by \(k\), its
constant quadratic price term scales by \(k^2\), and the cost
\(C(t,p)\) is unchanged. For the normalized pointwise support,
\[
 \sup_{0<s\le R}\frac{-C+s k P}{s^2}
   = k^2\sup_{0<q\le kR}\frac{-C+qP}{q^2}.
\]
Thus an upper coefficient \(U(kR)\) verified using the original
witness gives an upper coefficient
\(\tau-k\gamma+k^2(U(kR)+\gamma-\tau)\) at the larger radius \(R\).
The replay multiplies the strictly negative coefficient by
the squared lower moment radius in each of the following
intervals.

| Rate | Lower radius | Upper radius | Scale \(k\) |
| --- | ---: | ---: | ---: |
| \(0.825\) | \(0.015\) | \(0.021\) | \(1\) |
| \(0.825\) | \(0.021\) | \(0.030\) | \(0.70\) |
| \(0.825\) | \(0.030\) | \(0.031\) | \(0.70\) |
| \(0.830\) | \(0.015\) | \(0.022\) | \(1\) |
| \(0.830\) | \(0.022\) | \(0.032\) | \(0.72\) |
| \(0.830\) | \(0.032\) | \(0.034\) | \(0.72\) |
| \(0.835\) | \(0.015\) | \(0.026\) | \(1\) |
| \(0.835\) | \(0.026\) | \(0.038\) | \(0.72\) |

[Annular radial comparison (SD5)](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#annulus-dependent-weights-in-the-radial-bound)
· [Relative comparison (HRP2)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md#strict-local-comparison-throughout-the-higher-rate-bands)

### Joining a chord across the change of probe

Let \(\beta_L,\beta_R\) be the moments of two physical probes
for the same balanced profile. Suppose the right radial
compression at an intervening rate \(r\) has parameters \(c,\tau\)
and lower diagonal row \(w(t)\). With
\(E=\int w|p-b|^2\,d\nu\), an adverse profile \(X_r\ge0\) satisfies
\(E\le\tau|\beta_R|^2/(1-c)\) by (RS1).
Center both probes against \(d\nu/w\), and write \(G\) for their
two-by-two Gram. In \(L^2(w\,d\nu)\), the two representers are the
centered probes divided by \(w\). Project each label's displacement
onto the right representer. The left moment then differs from
\((G_{LR}/G_{RR})\beta_R\) by a vector with norm at most
\[
 \sqrt{G_{LL}-G_{LR}^2/G_{RR}}\,
 \sqrt{E-|\beta_R|^2/G_{RR}}.
\]
Balance permits both centerings and the projection removes
the right component exactly. Therefore
\[
 |\beta_L|\ge
 \left(\frac{G_{LR}}{G_{RR}}
     -\sqrt{\left(G_{LL}-G_{LR}^2/G_{RR}\right)
              \left(\frac{\tau}{1-c}-\frac1{G_{RR}}\right)}
 \right)|\beta_R|.
 \tag{RC3}
\]
The replay verifies the positive denominators and nonnegative
radicands on the Gram used below.

For FIRST and \(\varphi_{835}\) the transported row on
\([0.82,0.835]\), with \(c=0.866\) and \(\tau=0.681\), verifies
the factor in (RC3) exceeds \(0.62\).
By (HRP2), an adverse nonconstant profile between \(0.82\) and
\(0.825\) has \(|\beta_{835}|>0.015\). At the left endpoint its
FIRST moment is either above \(0.015\), where (RC1) gives a
reserve of \(10.8\cdot10^{-6}\), or within the left inner ball,
where its squared moment pays at least
\(0.139(0.62\cdot0.015)^2>10.8\cdot10^{-6}\).
The \(0.139\) coefficient is verified by replaying the last
\(0.001\) slab through \(0.82\) with the original relative witness.

For left and right endpoint reserves \(\delta_L,\delta_R\)
and curvature cap \(K\), (RC2) gives strict negativity at
interior correlation whenever
\[
 \frac{K(u-\ell)^2}{2}<(\sqrt{\delta_L}+\sqrt{\delta_R})^2.
 \tag{RC4}
\]
This follows by dividing the endpoint reserve terms by
\(\lambda(1-\lambda)\) and minimizing the result.
For the first chord use \(K=9/4\) and the two reserves
\(10.8\cdot10^{-6}\) and \(6\cdot10^{-6}\). The two remaining
chords use \(K=5/2\) and the reserves in the endpoint table.
The same probe \(\varphi_{835}\) applies at both ends of those
two chords, and (HRP2) controls the complementary ball throughout.
This proves the strict width comparison for every nonconstant
balanced profile on the connected interval \([0.82,0.835]\).
The equality and voting transfer are the same as for the original
band.

    .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_probe_transition.py --workers 5

[Directed probe-transition checker](check_three_cell_radial_angular_probe_transition.py)
· [Exact annular price and cover inputs](three_cell_radial_angular_price_annuli.json.xz)

## Continuous comparison through \(0.85\) with the third probe

On \([0.835,0.85]\), use \(\varphi_{850}\) from (HRP1) and write
\(\beta_{850}=\int\varphi_{850}(p-b)\,d\nu\).
The directed moment caps \([-0.2300,0.2905]\) and the label sum
enclose the feasible ordered moment polygon. The outer replay
uses the sharp fine diagonal row at each endpoint, with Laguerre
degree 36, \(\tau=13/20\), and a uniform relative tail upper
bound \(91155/2^{30}\). It checks (SD5) for every annular
coefficient used by a witness before applying (RP5).
Each outer triangle has deficit larger than \(9.4\cdot10^{-6}\).

| Rate | Cover radius | Outer triangles | Inner triangles |
| --- | ---: | ---: | ---: |
| \(0.840\) | \(0.025\) | 167 | 12 |
| \(0.845\) | \(0.023\) | 198 | 62 |
| \(0.850\) | \(0.0293\) | 100 | 10 |

The same absolute reserve holds from \(|\beta_{850}|=0.008\)
to the inner cover radii. Use the scaled relative prices as
above, with pointwise radial compressions on the row transported
from \(0.835\) and Laguerre degree 32. The intervals in the last
column are contiguous at each rate. The checker verifies the
scale and reserve on every bin.

| Rate | \(c\) | \(\tau\) | Finite coefficient | Balance price before scaling | Covered moment range |
| --- | ---: | ---: | ---: | ---: | ---: |
| \(0.840\) | \(0.875\) | \(0.68\) | \(0.8746\) | \(0.195149\) | \([0.008,0.023]\) |
| \(0.840\) | \(0.890\) | \(0.65\) | \(0.8895\) | \(0.195149\) | \([0.023,0.025]\) |
| \(0.845\) | \(0.888\) | \(0.68\) | \(0.8875\) | \(0.195149\) | \([0.008,0.023]\) |
| \(0.850\) | \(0.906\) | \(0.68\) | \(0.9055\) | \(0.195149\) | \([0.008,0.027]\) |
| \(0.850\) | \(0.902\) | \(0.682\) | \(0.9015\) | \(0.315149\) | \([0.027,0.0293]\) |

The last two bins at \(0.840\) and last three at \(0.850\) use
both endpoints of the amplitude range in (RP11). For
\(0<L\le s\le R\) and a radial panel \([u_l,u_h]\) in \(u=\sqrt t\),
the variable \(y=\min(u,1)/s\) lies in
\[
  \left[\frac{\min(u_l,1)}{R},\frac{\min(u_h,1)}{L}\right].
\]
The support of \(-\widetilde C y^2+Py\) over that interval
is convex in the two coefficients used for dependent rounding.
When the critical point lies outside the interval, the maximum
occurs at the nearer endpoint. On the small-width Taylor pieces
\(\alpha\le|z|\le b_0\le0.05\), the variable is \(y|z|\), with
bounds \([\alpha\min(u_l,1)/R,\ b_0\min(u_h,1)/L]\).
The tail may still use the unconstrained maximum. Scaling the
prices by \(k\) replaces \([L,R]\) by \([kL,kR]\) in the
normalized support estimate. Each negative upper coefficient
is multiplied by \(L^2\) to obtain the absolute reserve.
The balance price is free because \(\int(p-b)\,d\nu=0\).

For the first chord between \(0.835\) and \(0.840\), use (RC3)
with both probes centered in the reciprocal sharp row based at
\(0.835\). The right-probe compression on \([0.835,0.85]\)
uses \(c=0.833\), \(\tau=0.67\), and finite coefficient \(0.8325\).
The directed Gram gives \(|\beta_{835}|>0.844|\beta_{850}|\)
when \(\beta_{850}\ne0\) on the adverse class. By (HRP2) such a
nonconstant profile has \(|\beta_{850}|>0.008\).
At \(0.835\), if \(|\beta_{835}|\le0.015\), the last
\(0.001\) slab of the old inner comparison gives a deficit of
at least \(0.156|\beta_{835}|^2>7\cdot10^{-6}\).
Larger old moments have the established \(8.3\cdot10^{-6}\)
endpoint reserve. Apply (RC4) with \(K=2.57\) to the first
chord and reserves \(7\cdot10^{-6}\), \(9.4\cdot10^{-6}\).
For the other two chords use \(K=2.84\) and
\(9.4\cdot10^{-6}\) at both ends. The same physical probe is
used at both endpoints of these two chords.

The directed inner comparison (HRP2) applies whenever
\(|\beta_{850}|\le0.008\) throughout \([0.835,0.85]\).
Together the three chords and that inner ball exhaust every
nonconstant balanced width profile on the closed interval.

[Directed probe-transition checker](check_three_cell_radial_angular_probe_transition.py)
· [Exact annular price and cover inputs](three_cell_radial_angular_price_annuli.json.xz)
· [Relative comparison (HRP2)](THREE_CELL_HIGH_RATE_RADIAL_COMPRESSION.md#strict-local-comparison-throughout-the-higher-rate-bands)
