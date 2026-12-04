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
