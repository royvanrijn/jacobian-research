# Continuous inner D900 comparison through .892

The independently centered-arc envelope is strictly smaller than the
simplex value for every nonconstant balanced width profile of fixed
D900 moment norm at most \(.0259\) throughout \([.890,.892]\).
The left reserves come from the full inner comparison at \(.890\).
The directed right endpoint margins are in units of \(|\beta|^2\).

| Norm interval | Ordered moment angle | Relative reserve |
| --- | --- | ---: |
| \([0,.006]\) | All | .0094 |
| \([.006,.012]\) | All | .027 |
| \([.012,.01675]\) | All | .00507 |
| \([.0167,.019]\) | All | .000185 |
| \([.01895,.020]\) | All | .0012 |
| \([.01995,.0215]\) | All | .0064 |
| \([.02145,.0235]\) | \(0^\circ\)–\(20^\circ\) | .042 |
| \([.02145,.0235]\) | \(20^\circ\)–\(40^\circ\) | .0054 |
| \([.02145,.0235]\) | \(40^\circ\)–\(60^\circ\) | .0039 |
| \([.02345,.02595]\) | \(0^\circ\)–\(20^\circ\) | .0205 |
| \([.02345,.02595]\) | \(20^\circ\)–\(40^\circ\) | .0051 |
| \([.02345,.02595]\) | \(40^\circ\)–\(60^\circ\) | .00136 |

Write \(u(r)=\sqrt{1-r^2}/r\). The noise-coordinate chord keeps
the \(D_{.888}\) radial row and verifies the width budget with
\(c=.90367763\) and \(\tau=.64\). Its directed relative curvature
debit is below \(.003083735\). Partition the norm intervals and
the ordered-angle sectors by all their endpoints. For each piece
use a matching left and right reserve \(A,B\). The minimum
of \((\sqrt{u(.890)A}+\sqrt{u(.892)B})^2\) minus the debit
exceeds \(.00249521\). This verifies strict loss on the whole
band when \(|\beta|>0\). At \(\beta=0\) the strict radial
coefficient gives strict loss for every nonconstant width profile.

The certificate keeps the same ordered angle throughout the
radial integration. The cell ending at \(.020\) uses 12
subsectors with a shared price. In the last two annuli there
are three sector-specific prices. If the projection of the
local response in the angle direction has derivative at most
zero at the low-angle endpoint, any positive maximum is
bounded by the value at that endpoint. The analogous rule
uses derivative at least zero at the high-angle endpoint.
Indeed the projection is sinusoidal, the sector is narrower
than \(\pi/2\), and an interval beginning downhill at a
nonpositive value cannot reach a positive part before passing
the minimum and then traveling at least \(\pi/2\). In the
remaining cases, the secant cap and the norm bound both apply.
[Relative noise-coordinate chord](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md)
· [Left endpoint inner proof](THREE_CELL_D900_INNER_0890.md)

## Balanced radial residual prices

Fix an endpoint rate \(\rho\), a certified annular radial row
\(c(t)D_*(t)\), a D900 moment \(\beta=\int\phi z\,d\nu\), and
the verified radial tail \(t_*\). Put \(C(t)=(c(t)-t_*)D_*(t)\)
and \(Q_{\rm head}=\sum_{j=1}^N \rho^{2j}L_j\otimes L_j\).
The annular Gram test certifies
\[
 H=C-Q_{\rm head}+\tau\phi\otimes\phi\succeq 0
\]
on functions of ordinary mean zero. Let \(g\) be a balanced
scalar step function. Write \(s=|\beta|>0\), \(e=\beta/s\),
and \(\beta_g=\int\phi g\,d\nu\). Apply the Gram inequality
to the three functions \(z_i-\beta_i g\). Expanding the
squares and putting back the original radial tail gives
\[
 \begin{aligned}
 Q_{\rm radial}(p)\le{}&
 s^2\tau(1-\beta_g)^2+\int c(t)D_*|z|^2\,d\nu\\
 &-2s\int [(C-Q_{\rm head})g](e\cdot z)\,d\nu
       +s^2\langle g,(C-Q_{\rm head})g\rangle .
 \end{aligned}
\]
In the relative price problem the radial response
\(\gamma\phi-\xi\) thus becomes
\(\gamma\phi+2Q_{\rm head}g-\xi-2Cg\).
The intercept gains
\(\tau[(1-\beta_g)^2-1]+\langle g,(C-Q_{\rm head})g\rangle\).
The same ordered label direction \(e\) is retained throughout
the support integral.

The input gives rational step heights \(q_j\) on the angular
price intervals \([t_j,t_{j+1}]\). On these intervals set
\[
 g=q_j-\frac{\sum_jq_j(e^{-t_j}-e^{-t_{j+1}})}{1-e^{-16}},
\]
and outside \([0,16]\) set \(g=0\). Its ordinary Gaussian
mean is exactly zero. Laguerre primitives evaluate the head
terms, and common refinement of the step and radial row
intervals gives the incomplete gamma integral of \(Cg^2\).
The polynomial part of the linear price uses the existing
Gaussian moment bound in the unbounded tail. The radial
Gram pivot for the annulus ending at \(.0215\) exceeds \(.00732\).
The two last positive-angle prices enclose \(D_*\) directly in
the signed linear test, avoiding division by and multiplication
by the same radius interval.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_partial_inner_0892.py

[Relative noise-coordinate chord](THREE_CELL_D900_RELATIVE_NOISE_CHORD.md)
· [Left endpoint inner proof](THREE_CELL_D900_INNER_0890.md)
· [Exact checker](check_three_cell_d900_partial_inner_0892.py)
· [Rational inputs](three_cell_d900_inner_0892_partial.json)
