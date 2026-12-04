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

## D875 endpoint covers through \(0.865\)

The D875 probe is the fixed physical polynomial
\(\varphi_{875}(t)=\sum_{j=1}^{48}y_j(7/8)^j L_j(t)\) with the
dyadic coordinates in the sharp radial witness. Write
\(\beta=\int\varphi_{875}(p-b)\,d\nu\).
At \(r=.855\) use the ordered moment polygon with caps
\((.3046,.2328)\), and at \(r=.860\) use \((.3044,.2326)\).
The directed tercile test gives the second pair of caps, which
also fits inside the first. At each rate verify (SD5) for every
annular row, using the sharp fine diagonal and Laguerre degree 48.
The two directed (RP5) covers give the following bounds.

| Rate | Cover radius | Outer triangles | Inner triangles | Outer deficit lower bound |
| --- | ---: | ---: | ---: | ---: |
| \(.855\) | \(.025\) | 123 | 20 | \(9.4\cdot10^{-6}\) |
| \(.860\) | \(.025\) | 143 | 12 | \(10.4\cdot10^{-6}\) |

Extend these endpoint reserves to \(|\beta|\ge .0092\) by using
the lower row transported from \(.835\) and two fixed D875 phase
witnesses. The directed degree-48 radial compression is
\((c,\tau,k)=(.930,.62,.9295)\) at \(.855\) and
\((.953,.62,.9525)\) at \(.860\). Both endpoints of each
amplitude bin are retained in the support for (RP11). The
checker multiplies the strict negative upper coefficient by the
squared lower radius of the bin to pay the absolute reserve.

| Rate | Moment bins | Smallest deficit lower bound |
| --- | --- | ---: |
| \(.855\) | \([.0092,.012]\), \([.012,.020]\), \([.018,.025]\) | \(10.70\cdot10^{-6}\) |
| \(.860\) | \([.0092,.0115]\), \([.0115,.016]\), \([.016,.021]\), \([.020,.025]\) | \(10.55\cdot10^{-6}\) |

On the first slab \([.850,.855]\), the two-sided probe
comparison and transferred D850 prices give strictness when
\(|\beta|\le.0092\). For larger moments, the left endpoint
reserve is at least \(9.4\cdot10^{-6}\) by (RC3) and the
verified old endpoint estimates. The right endpoint reserve
is given above. The curvature cap \(3\) and (RC4) then pay the
whole chord.

The same D875 probe applies throughout \([.855,.860]\).
The transferred row with \(c=.953\) is valid there.
With the first phase witness the relative upper coefficient
is below \(-.08\) at radius \(.0092\) on each of the five
successive \(.001\) slabs. A zero moment is strict for a
nonconstant profile by the radial compression. For larger
moments the endpoint reserves \(9.4\cdot10^{-6}\) and
\(10.4\cdot10^{-6}\) pay (RC4) with curvature cap \(3.15\).
Thus the strict width comparison holds throughout
\([.850,.860]\).

[Directed D875 checker](check_three_cell_radial_angular_d875.py)
· [Endpoint prices and covers](three_cell_radial_angular_d875.json.xz)
· [Sharp transport and two-sided probe comparison](THREE_CELL_SHARP_ANGULAR_DIAGONAL.md#sharp-radial-transport-from-0850-to-0900)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875.py --workers 7

### Relative joining through \(0.865\)

The endpoint \(0.865\) uses the same D875 probe and \(0.025\)
cover radius. Its directed cover consists of 110 outer and 15
inner triangles, with outer deficit exceeding \(16\cdot10^{-6}\).
The \(0.86\) outer reserve \(10.4\cdot10^{-6}\) and the
curvature cap \(3.34\) pay (RC4) when \(|\beta|\ge.025\).

For smaller moments use curvature proportional to the squared
width deviation. Let \(F_i\) be the difference of the centered
arc of width \(p_i(t)\) and the centered reference arc \(f_0\)
of width \(1/3\), viewed as indicator functions. Positivity of
the Hermite coefficients of \(T_r''\) gives
\(X_r''\ge2\sum_i\langle F_i,T_r'' f_0\rangle\).
The angular derivative of \(T_r f_0\) is the difference of the
angular densities at the two reference arc endpoints, divided
by \(2\pi\). For \(x=r^2t/(1-r^2)\), set \(s=\sqrt x\),
\(H(s,c)=K_{s^2}(c)\), \(a=1-c^2\), \(y=s\sqrt a\), and \(z=sc\).
Differentiating (DV1) gives
\[
\begin{aligned}
 H_s&=\sqrt\pi\,c(1-2y^2)e^{-y^2}(1+\operatorname{erf}z)
                 -2as e^{-s^2},\\
 sH_{ss}&=\sqrt\pi\,c(4y^4-6y^2)e^{-y^2}(1+\operatorname{erf}z)
                    +2s e^{-s^2}\big[(2c^2-1)+2a^2s^2\big].
\end{aligned}
\]
Maximizing the elementary exponential factors gives
\[
 |H_s|\le B_1=2\sqrt\pi+\sqrt{2/e},
 \qquad
 |sH_{ss}|\le B_2=4\sqrt\pi e^{-1/2}+\sqrt{2/e}
                         +4(3/2)^{3/2}e^{-3/2}.
\]
On \([\ell,u]\), the chain rule gives
\(\lvert\partial_r^2 K_x(c)\rvert
 \le (3uB_1+B_2/\ell)(1-u^2)^{-5/2}\sqrt t=L\sqrt t\).
The second derivative in the width of the angular integral of
\(T_r''f_0\) is \(\pi\partial_\theta T_r''f_0(\pi p_i)\), with
absolute value at most \(L\sqrt t\). The first-order width
terms cancel by the label sum. The integral Taylor remainder
therefore gives
\[
 X_r'' \ge -L\int \sqrt t\,|p-b|^2\,d\nu .
\]
The derivative bounds are integrable, and \(T_r''\) is a bounded
operator on every compact subinterval of positive rates.

If \(X_r\ge0\) at some \(r\in[.860,.865]\), the transported sharp
radial bound gives \(\int d_\ell|p-b|^2\,d\nu
\le\tau|\beta|^2/(1-c)\). For \(t\le20\) charge the directed
maximum of \(\sqrt t/d_\ell(t)\). For \(t>20\) use the bound
\(|p-b|^2\le2/3\). On \(|\beta|\ge.0092\) this gives
\(X_r''\ge-11759|\beta|^2\) throughout the slab. The \(0.860\)
endpoint has relative deficit \(0.0746|\beta|^2\) through
radius \(0.025\). A right endpoint reserve \(0.0188|\beta|^2\)
suffices by (RC4) after division by \(|\beta|^2\).

At \(0.865\), the transported \(.835\) row with
\((c,\tau,k)=(.983,.66,.9825)\) and the first phase witness
give a relative deficit at least \(0.0553\) on
\([.0092,.0115]\). They also give strictness throughout
\([.860,.865]\) on the ball of radius \(.0092\), using five
\(.001\) slabs. The zero moment follows from radial absorption.

For the other annuli, use the old lower row below \(t=.20\)
and the sharp \(.860\) row above. The Gram verifies
\((c,\tau,k)=(.864,.66,.8637)\). Write \(g\) for the
first-harmonic phase residual and \(\mu=\mu_1\) for its
tilted radial measure. Weighted Cauchy–Schwarz gives
\(\operatorname{Var}_{\mu}(g)\ge\int(1-F)|g|^2\,d\mu\) if
\(F>0\) and \(\int F^{-1}\,d\mu\le1\). On disjoint core and
tail regions \(I,J\), use \(F=\eta\) on \(I\), \(F=1\)
in the middle, and
\[
 F=1+\frac{\mu(I)(1/\eta-1)}{\mu(J)-\mu(I)(1/\eta-1)}
 \quad\text{on }J .
\]
The denominator is positive in the directed test. The core
variance cost and the tail charge enter the same phase support.

The directed relative deficit exceeds \(0.0188\) on
\([.0115,.0165]\), \([.016,.021]\), \([.020,.0235]\), and
\([.023,.025]\), with price scale \(0.92\) on the last bin.
The absolute outer chord, the relative middle chord and the
common inner estimate exhaust all moments.

## The fourth D875 slab through \(0.870\)

At \(r=.870\), verify the sharp fine row with Laguerre degree
48 and the same D875 physical probe. The annular prices give
two complete covers of the ordered moment polygon.

| Radius of the inner triangles | Outer triangles | Inner triangles | Outer deficit lower bound |
| --- | ---: | ---: | ---: |
| \(.025\) | 281 | 48 | \(12.5\cdot10^{-6}\) |
| \(.023\) | 269 | 57 | \(5.9\cdot10^{-6}\) |

Above radius \(0.025\), the absolute chord with cap \(3.53\)
and left reserve \(16\cdot10^{-6}\) applies throughout
\([.865,.870]\). The second cover extends strictness at the
right endpoint below radius \(0.025\).

### The smaller relative curvature charge

For \(t\le18\), subtract \(.06\sqrt t\) from the sharp
\(.865\) diagonal row \(d_\ell(t)\). Leave the row intact
for \(t>18\). On each constant piece below the cutoff use
a piecewise constant lower enclosure of the subtracted row,
splitting the piece in \(1+\lfloor 8(b-a)\rfloor\) parts
and using the right endpoint for \(\sqrt t\). On the origin
piece subtract \(.06\) from the coefficient of \(\sqrt t\).
The directed radial bound with finite coefficient \(.999978\),
total coefficient \(1\), and \(\tau=.5957\) shows that a profile
adverse on the slab satisfies
\[
  .06\int_{t\le18}\sqrt t\,|p-b|^2\,d\nu
       \le .5957|\beta|^2 .
\]
The remaining integral is at most \((2/3)\Gamma(3/2,18)\).

Use the same curvature derivation as for the third slab,
keeping the signs when combining \(H_s\) and \(sH_{ss}\).
In units of \(\sqrt t/(1-r^2)^{5/2}\), the derivative is
\(3rH_s+sH_{ss}/r\). Its first term contains
\[
 \bigl(3r-6(r+1/r)y^2+4y^4/r\bigr)e^{-y^2}.
\]
The absolute extrema are bounded by the value at zero and the
two positive critical points of this quadratic times the
exponential in \(y^2\). The second term is
\[
 2s e^{-s^2}\bigl[(1-2a)/r-3ra+2a^2s^2/r\bigr].
\]
The bracket is convex in \(a\in[0,1]\), so its upper bound
follows from the endpoints and its lower bound is
\(-1/r-3r\). This gives a directed angular coefficient below
\(428.202\) on the slab. Combining it with the subtracted
row and the cutoff tail gives
\(X_s''\ge-4252|\beta|^2\) for any adverse profile with
\(|\beta|\ge.0092\), for all \(s\) on this slab.

### Signed small-width phase bounds

For \(\sum_i z_i=0\) in the three-label plane, let \(P\)
denote orthogonal projection onto that plane and take powers
componentwise. The identities
\[
 P(z^3)=|z|^2z/2,\qquad
 |P(z^2)|=|z|^2/\sqrt6,\qquad
 \sum_i z_i^4=|z|^4/2
\]
follow from the cubic polynomial with roots \(z_1,z_2,z_3\).
In the small-width part of the phase-price support, use
Taylor expansion of \(\sin(m\pi p_i)/(m\pi)\) through the
cubic. The centered cubic adds to the linear term as a
multiple of \(z\), and the quadratic response is bounded
using the displayed norm. The sum of the fourth-order
remainders is bounded using \(\|z^4\|_2\le |z|^4/2\).

In the diagonal cost, keep its cubic coefficient
\(\pi\sqrt3 K'_x(-1/2)/3\) and add the cubic from the
first-harmonic residual \(W\). The quadratic and cubic
coefficients of that residual are \(W/4\) and
\(-W\pi\sqrt3/4\). For the fourth-order error, use
\(|K'_x|\le\sqrt{\pi x}e^{-x}\) and
\(|K''_x|\le4xe^{-x}\) for nonpositive cosine. The sine
remainder in the residual has norm at most
\(\pi^2|z|^3/(6\sqrt3)\) by
\(\sum_i z_i^6\le |z|^6/3\).
These estimates bound the remainder on the small-width region
\(|z|\le.04\), where all intermediate cosines are nonpositive.
The directed width grid covers the complementary region.

The two exact phase witnesses with weighted first-harmonic
residual use the hybrid lower row with old prefix \(t<.20\).
The band, midpoint and right-endpoint radial coefficients
are respectively \(.891,.863,.882\), all with \(\tau=.70\).
The common small radius \(.0092\) directs a relative deficit
above \(.012\) on five successive \(.001\) slabs.
At \(r=.8675\) the directed annuli pay relative deficit
\(.022\) from \(.0092\) to \(.025\). At \(r=.870\) they pay
relative deficit \(.001\) through radius \(.023\), and the
second outer cover supplies a strict bound through \(.025\).
Each half-length chord on this intermediate region charges
less than \(.01329|\beta|^2\), so the midpoint reserve alone
suffices. The small-radius, relative and absolute comparisons
therefore join the entire fourth slab.

### Directed pointwise radial secants

At a fixed rate, a second directed enclosure integrates the local
price support from (RP5) using radial secants. It uses the same radial
compression (SD5) and angular Dirichlet form (RP4).

Let t=u², so dν(t)=2u exp(−u²)du. Split the radial integration interval
at the original step probes, the sharp radial row boundaries, and all
annular weight boundaries. Add a uniform u grid. On each resulting
interval [a,b], let V(u,p) be the local expression with the diagonal
sum truncated by (DV7); write p_i=1/3+z_i. The truncation discards
nonpositive terms, so V is an upper bound on the local expression.
A width bound for points where the **full** local expression is positive
can still use the full sharp lower diagonal row. In particular use the
canonical width-radius bound with any interval enclosure of the local
linear price and angular scores and with the interval lower bound on
(1-c)d*. The truncated score may then be maximized over that width box.
It vanishes at balanced widths, so its restricted maximum is
nonnegative.

For all retained p suppose \partial_u² V(u,p) ≥ −L. Subtracting the
quadratic \(L(u-a)(b-u)/2\) gives a convex function of u, so
\[
 V(u,p)\le
 \frac{b-u}{b-a}\sup_{p'} V(a,p')
 +\frac{u-a}{b-a}\sup_{p'}V(b,p')
 +\frac{L}{2}(u-a)(b-u).
\]
Its integral is bounded by the endpoint support bounds weighted by the
exact integrals of the linear interpolation weights. The last term
costs at most \(L(b-a)^2\nu([a²,b²])/8\). The weight computation uses
\(\int 2u²e^{-u²}du=-u e^{-u²}+\sqrt{\pi}\operatorname{erf}(u)/2\).

The radial energy term contributes no curvature on a panel, because
the sharp-row minorant is either affine in u or constant on each of
its prescribed pieces. The residue from the radial moment price
uses the second derivative of the polynomial \(\varphi(u²)\).
The diagonal weights and angular price densities use
\[
 g_n(u)=\Gamma(1+n/2)(2\sqrt\kappa\,u)^n e^{-\kappa u²}/n! .
\]
They obey \(g_{n+2}=2\kappa u² g_n/(n+1)\) and
\[
 g_n''=2\kappa\{ n g_{n-2}-(2n+1)g_n+(n+1)g_{n+2}\},
\]
where the first term is zero at n=1. Use interval bounds obtained
from the endpoints and unimodal peak at \(\kappa u²=n/2\).
A bound on \(\sum |z_i|\) is min(4/3,3R) when the local width radius R
is finite. The mean-value bounds on the variation of \(\sin²(mπp_i)\)
and \(\sin(mπp_i)\) from balanced width are respectively capped by 1
and 2 and linear in \(|z_i|\) with constant mπ. These establish
the implemented bound L for the full retained width set.
The tail beyond t=16 and the exact Dirichlet variance charges are
taken from the existing checker.

#### Signed width interpolation

At a fixed radial boundary, use the canonical dyadic grid on the
width simplex, intersected with a symmetric width cube if required.
For a grid vertex p, coordinate i, let L_i(p_i) be the positive part
of an upper bound on minus the width second derivative on the
union of its two neighboring width intervals. Both derivatives are
computed from the actual local objective. In particular the positive
radial second derivative 2c d* enters with a minus sign. Cosine and
sine extrema are enclosed at endpoints and periodic turning points.

Every usual grid triangle is supported on one grid interval in each
label coordinate. The interpolation error of a scalar twice
differentiable function with second derivative at least −L is bounded
by \(L \,\mathrm{mesh}^2/8\) on such an interval. Each vertex of
the grid triangle uses a bound L_i at least as large as the
supremum of the negative curvature across that common interval.
Adding the interpolation inequalities in all three labels and
taking the barycentric average therefore bounds the objective at
any width by
\[
 \max_v\left[V(u,v)+\frac{\mathrm{mesh}^2}{8}
                         \sum_i L_i(v_i)\right].
\]
The support stays joint in all three labels. The implementation uses
outward dyadic rounding when multiplying the vertex penalty by
the squared mesh and explicitly checks the intermediate integer
bounds before multiplication. It visits both one-sided endpoints at
a breakpoint with discontinuous annular weights or angular probes.


[Fourth-slab checker](check_three_cell_radial_angular_d875_fourth.py)
· [Two outer covers and phase inputs](three_cell_radial_angular_d875_fourth.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875_fourth.py --workers 7

## The fifth D875 slab through \(0.875\)

The right endpoint cover at \(\rho=7/8\) consists of 304
outer and 28 inner triangles with handoff radius \(.016\).
The directed outer deficit exceeds \(14.1\cdot10^{-6}\).
The comparison on \([.870,.875]\) keeps the D875 probe and
uses the fine sharp radial rows at \(.870,.8725,.8718\),
and \(.875\). Their verified pairs \((c,\tau)\) are
\((.8591,.6272)\), \((.848,.62)\), \((.8468,.62)\), and
\((.8509,.6186)\). The first is valid on the entire slab.
The other rows are used at their corresponding points.
Each check includes the degree-48 radial tail.

### Weighted residuals for several Gamma measures

In (RP10), keep the same Dirichlet square decomposition and
step witness \(Z\). For each kept polar degree \(n\), choose
a core \(I_n\) and a common disjoint tail \(J\). Apply the
weighted variance bound with measure \(\mu_n\), core \(I_n\),
and tail \(J\). Thus \(F_n=\eta\) on \(I_n\), \(F_n=1\)
in the middle, and
\[
  F_n=\frac{\mu_n(J)}{\mu_n(J)-\mu_n(I_n)(1/\eta-1)}
  \quad\text{on }J .
\]
Each denominator is strictly positive in the directed test.
These bounds are applied to the residual
\(g=h_{mi}-s d_m e_i Z\) with the appropriate measure \(\mu_n\).
In the notation of (DV7), the resulting weight for frequency
\(m\) is
\[
 W_m(t)=\sum_{n} q^\oplus_{n,m}a_n(x)(1-F_n(t)).
\]
Here \(a_n\) is the local polar density coefficient and the
sum uses only the degrees included in the weighted extraction.
In (RP10), the cost acquires \(\sum_{m,i}W_m h_{mi}^2\),
the angular response uses \(g_m-W_m Z\), and the fixed
phase coefficient subtracts \(\sum_m d_m^2\int W_m Z^2\,d\nu\).
The eight or ten weighted degrees depend on the exact witness.
The original Dirichlet test still retains degrees through 16.

In the signed small-width expansion for frequency \(m\),
let \(d_m=\cos(m\pi/3)\),
\(q_m=-m\pi\sin(m\pi/3)/2\), and
\(R_m=(m\pi)^2/(6\sqrt3)\).
The new terms add \(W_m d_m^2\) to the quadratic coefficient
and \(2W_m d_m q_m\) to the cubic. The remaining error in
the cost is at most \(|z|^4\) times
\[
 \sum_m \left(
  2|W_m d_m|R_m+
  \max(0,-W_m)\bigl(|q_m|/\sqrt2+R_m|z|\bigr)^2
 \right).
\]
This follows from the centered power identities and the bound
\(R_m|z|^3\) on the norm of the third-order sine remainder.
The width rounding uses extra curvature \(6\sum_m|W_m|\)
because each squared sine departure is divided by
\((m\pi)^2\). The radial tail charges the same residual
weights using the decreasing polar coefficients there.

### Joining the whole slab

The subtracted row on \(t\le18\) with coefficient \(.06\)
now starts with the \(.870\) sharp row. Its degree-48
Gram bound has \(\tau=.6107\) and finite level \(.999962\).
The radial tail is below \(.000037044\). The signed kernel
curvature coefficient is below \(471.445\). For any
adverse profile with \(|\beta|\ge.008\), this gives
\[
 X_r''\ge-4800|\beta|^2
       \qquad (.870\le r\le.875).
\]
Ten subslabs of length \(.0005\) give relative deficit
\(.006\) up to radius \(.008\). The radial bound covers the
zero moment. At \(r=.875\) the directed inner estimate pays
relative deficit \(.009\) on \([.008,.016]\) and the outer
cover pays absolute deficit \(14.1\cdot10^{-6}\) thereafter.
At \(r=.870\), the proven estimates give relative deficit
at least \(.001\) on \([.008,.023]\) and absolute deficit
\(5.9\cdot10^{-6}\) for larger moments.

For \(|\beta|\in[.008,.0214]\), use the relative reserve
\(.010\) at \(.8725\), with two chord charges of \(.015\).
On \([.0208,.023]\), use the earlier anchor \(.8718\)
with relative reserve \(.006\). Its chord charges are
\(.007776\) and \(.024576\). In the second chord use the
\(.875\) outer reserve divided by \(.023^2\) as a lower
bound on the relative reserve. On \([.023,.025]\), use
the full relative chord with both endpoint reserves divided
by \(.025^2\). For \(|\beta|\ge.025\), use the absolute
chord with curvature cap \(3.74\) and endpoint reserves
\(12.5\cdot10^{-6}\) and \(14.1\cdot10^{-6}\).
The directed square-root reserve checks give strictness on
the full closed slab for every nonconstant width profile.

[Fifth-slab checker](check_three_cell_radial_angular_d875_fifth.py)
· [Endpoint and phase inputs](three_cell_radial_angular_d875_fifth.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875_fifth.py --workers 8

## The sixth D875 slab through \(0.8775\)

The D875 probe is held fixed on \([.875,.8775]\). The
point cover at \(.8775\) has 318 exterior triangles and 17
inner leaves, with handoff radius \(.020\) and a directed
exterior deficit greater than \(10^{-5}\). The cover uses
47 angular prices and 11 annular sharp-row schedules. The
Dirichlet price uses 13 angular frequencies, and the radial
secant evaluation uses polar degree 84 and diagonal degree 72
on each exterior triangle. For the width interpolation,
split the dyadic curvature multiply into quotient and remainder
before rounding upward. This keeps the same upper bound and
permits larger oscillations of the phase prices.

For the local comparison use the signed expansion and the
weighted Gamma residuals of the fifth slab. The inner checker
retains 56 diagonal polar degrees, uses a width lattice of
mesh \(1/420\), and applies the small-width Taylor estimate on
the centered label ball of radius \(7/200\). Across the whole
slab the \(.875\) sharp row allows \((c,\tau)=(.865,.64)\).
Five slabs of length \(.0005\) verify strict negativity up to
\(|\beta|=.008\), with the zero moment handled by the radial
bound. At the endpoint \(.8775\), the fine sharp row gives
\((c,\tau)=(.8579,.66)\). The six overlapping local comparisons
verify relative deficits greater than \(.020\) on
\(.008\le|\beta|\le.018\) and \(.0124\) on
\(.018\le|\beta|\le.020\).

The subtracted \(.875\) row uses coefficient \(.06\) on
\(t\le18\). Its degree-48 Gram verifies a rank-one bound with
\(\tau=.6168\) and a finite coefficient of \(.9999516\).
The tail is below \(.00004834\). For any adverse profile with
\(|\beta|\ge.008\), the resulting relative curvature bound is
\(X_r''\ge-5094|\beta|^2\). The chord charge is therefore
\(.01591875\) in units of \(|\beta|^2\). On \([.008,.016]\),
the left relative deficit is \(.009\). On \([.016,.020]\),
the left absolute deficit \(14.1\cdot10^{-6}\) supplies the
relative deficit \(14.1\cdot10^{-6}/.020^2\). Both join the
right relative deficit by the square-root reserve criterion. The absolute chord with curvature cap \(3.86\)
joins the two exterior covers beyond \(.020\). Hence the
strict width comparison holds throughout the closed sixth
slab, except for the constant balanced width profile.

[Sixth-slab checker](check_three_cell_radial_angular_d875_sixth.py)
· [Endpoint and phase inputs](three_cell_radial_angular_d875_sixth.json.xz)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875_sixth.py --workers 8

## The seventh D875 slab through \(0.880\)

Keep the D875 probe through \([.8775,.880]\). At \(.880\)
the directed exterior cover beyond \(|\beta|=.020\) has
304 one-probe price triangles and 36 projected two-probe
triangles. Another 10 triangles lie inside the endpoint
inner radius. The cover proves an unconditional exterior
deficit greater than \(6\cdot10^{-7}\).

Each one-probe price has its own annular radial weight and
nonnegative \(\tau\), both checked with the same physical
probe. The two-probe triangles all use the same four signed
strip prices and one joint price. For a profile whose gain
is at least \(-\epsilon\), each signed strip is a lower or
upper bound on one second-moment coordinate. The price
before that coordinate is a convex quadratic of the first
moment. On a given first-moment triangle it is at most the
affine interpolation of its vertex values.

Thus the lower and upper second-moment bounds may be
interpolated affinely from the triangle vertices. The
resulting joint set lies in the convex hull of the pairs
consisting of a triangle vertex and a corner of its
second-moment rectangle. Indeed, the same barycentric
weights give the interpolated intervals. To represent a
second coordinate inside one such interval, choose the
same interpolation fraction in that coordinate at each
vertex. The joint rotated quadratic is convex in both
moment vectors, so it suffices to check these 12 pairs.
Their bounds are below \(-\epsilon\) at
\(\epsilon=6\cdot10^{-7}\).

### The inner comparison and join

The inner checker uses the sixth slab's width lattice,
small-width Taylor radius and signed Gamma residuals.
The \(.8775\) sharp row with \((c,\tau)=(.8635,.66)\)
covers the small moment ball in the first two subslabs,
and the same sharp row with \((c,\tau)=(.871,.68)\)
covers the last three. All five subslabs have length
\(.0005\) and cover \(|\beta|\le.008\). At the \(.880\)
endpoint use its fine sharp row with \(c=.86816\) and
\(\tau=.6627\). The eight overlapping annuli throughout
\(.008\le|\beta|\le.020\) have strictly positive relative
deficits. The last three directed deficits are at least
\(.00203,.00322,.00073\).

For relative interpolation use the subtracted \(.8775\)
row with coefficient \(.055\) up to \(t=18\) and
\(\tau=.6292\). The degree-48 tail is below \(.000062922\).
The weighted width bound and the angular curvature
estimate give \(X_r''\ge-5963|\beta|^2\) on adverse
profiles above radius \(.008\). The relative chord charge
is \(.018634375\). Use the sixth endpoint deficit \(.020\)
through \(.018\) and \(.0124\) through \(.020\),
together with the respective right relative deficits.
Above radius \(.020\), the absolute chord with cap \(3.98\)
joins the \(.8775\) reserve \(10^{-5}\) to the \(.880\)
reserve \(6\cdot10^{-7}\).

[Seventh-slab checker](check_three_cell_radial_angular_d875_seventh.py)
· [Exterior prices and cover](three_cell_radial_angular_d875_seventh_outer.json.xz)
· [Inner phase inputs](three_cell_d875_seventh_angular_inner.json)

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_radial_angular_d875_seventh.py --workers 8
