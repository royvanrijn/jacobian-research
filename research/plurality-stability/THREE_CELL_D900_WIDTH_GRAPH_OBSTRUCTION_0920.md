# A fixed-head width-graph obstruction at .920

Use the [.920 signed radial and angular comparison](THREE_CELL_D900_JOINT_MOMENT_0920.md)
with the canonical fine sharp row \(D_*\), the two physical Laguerre
probes, and any verified positive radial compression of the ordinary
balanced radial kernel using \(cD_*\). Consider upper prices obtained by
taking the full angular diagonal and separately using
positive-semidefinite tangencies for the remaining radial quadratic
and the negative angular Laplacians. At one attainable head inside the
first-moment box \([.172,.201]\times[.166,.196]\), every such price has
strictly positive upper value when \(c\ge .89\), even if all angular
Laplacians are included and every price depends on that head.

This differs from the earlier
[fixed-quadratic price obstruction](THREE_CELL_D900_SINGLE_PRICE_OBSTRUCTION_0920.md).
The present obstruction uses one head. There is no head-mixing loss,
and the two-probe penalty cancels.

## A lower bound on every tangent price at one head

For each radius \(t\), let \(\mu_t\) be a probability law on
\(\Delta_3\) and let \(\bar p=\mathbb E_{\mu_t}p\). Require
\(\int\bar p\,d\nu={\bf1}/3\). Use \(z=p-{\bf1}/3\) and
\(h_m(p)=\sin(m\pi p)\) componentwise, and denote averages over the local
law by bars. Let \(B\) be the probe head of \(\bar p\).
The tangent price at \(B\) keeps the outer positive term
\(q_\Theta(B)\) and pays the fixed test cost. In its pointwise
support replace the supremum over \(p\) by the expectation over
\(\mu_t\). Every linear ordinary-balance and moment price cancels.
The remaining linear test responses depend only on \(\bar z\) and
\(\bar h_m\). For any positive quadratic \(H\), expanding
\(\langle g-\bar z,H(g-\bar z)\rangle\ge0\) shows that the
linearized negative residual costs at least
\(-\langle\bar z,H\bar z\rangle\). The identical comparison holds
for every angular tangent, including the full exact Laplacian.

Write \(F_{\mu,i}\) for the radial average, according to \(\mu_t\),
of the ordinary centered-arc indicator of width \(p_i\) on each
circle. Let \(G_\mu=S_{.920}(F_\mu)-S_{.920}(T)\). This vector
is used only to compute a mixed Fourier pairing.
Writing \(d_m(t)\) for the full positive angular row in the
unnormalized sine variables, the width-law lower bound is
\[
  G_\mu+
  c\int D_*\,\mathbb E_{\mu_t}|z-\bar z|^2\,d\nu+
  \sum_{m\ge1}\int d_m(t)\,
         \mathbb E_{\mu_t}|h_m(p)-\bar h_m|^2\,d\nu .             \tag{WG1}
\]
Indeed the radial compression uses
\(H=(c-e)D_*-Q_{\rm head}+\Phi\Theta\Phi^{\mathsf T}\), so
\(q_\Theta(B)-\langle\bar z,H\bar z\rangle+
c\langle\bar z,D_*\bar z\rangle
=\langle\bar z,(Q_{\rm head}+eD_*)\bar z\rangle\).
The latter is at least the true radial pairing. In each angular
sector the local expected square pays the square of the mean
plus the displayed variance. The square of the mean and its
full Laplacian combine into the exact mixed Fourier pairing.
The variance terms are nonnegative, so discarding positive polar
degrees gives rigorous lower bounds.

## Directed fixed-head witness

The rational width law has 861 atoms over 77 radial panels.
Its ordinary balance is exact. The two centered moment pairs
are enclosed near
\[
 (x_1,y_1,x_2,y_2)
 =(.1985352144,.1732764549,.1293112058,.1608837385).
\]
Since its mean widths comprise an ordinary balanced width profile,
this head is attainable. Directed integration against the actual
fine sharp row gives radial variance greater than .05990098.
The positive polar sum through degree 180 gives mixed gain
greater than \(-.137555150\) and angular-variance contribution
greater than .084429987. Their combined lower value at \(c=.89\)
exceeds .00018. Monotonicity in \(c\) follows from the sign of
the radial variance. At \(c=.92\) the same lower value exceeds
.00198. The mixed gain itself is below \(-.137\) by the uniform
polar tail bound.


## Effect of paying the angular variance

The [angular radial spectral gap](THREE_CELL_ANGULAR_RADIAL_SPECTRAL_GAP.md) gives the weighted Poincaré inequality with \(\alpha=1-r^2\) against each angular diagonal row:
\[
 A_m\succeq \alpha
 \left(D_m-\frac{d_m\otimes d_m}{\int d_m\,d\nu}\right).
\]
Here \(D_m\) denotes multiplication by \(d_m\).
Extract this quadratic before applying tangency to the positive
remainder. Retain the weighted phase means \(\int d_m h_m\,d\nu\)
as additional head entries. At those fixed entries the width-law
value loses \(\alpha\) times each local angular variance.
This claim concerns the effect of the extraction on the specified
law, which is an exact expectation over independent width responses
at each radius.

With \(\alpha=1-.920^2\), the same rational law gives
an upper less than \(-.0061\) on this repaired value even if \(c\)
is increased to one. The checker adds the full combined polar tail
and the worst radial correction \(e\|\bar z\|_{D_*}^2\) in the upper
direction. For each polar degree the average phase square dominates
the square of the mean plus the local variance, by Jensen's
inequality and the variance identity. Thus the same Parseval bound
controls the combined tail after extraction. This calculation
shows how the extraction removes this particular obstruction.
A complete region would still require upper bounds over the
coupled radial and phase moment body.

## Bounded numerical comparisons

An adaptive bank with one common quadratic, 15 one-point fits and a
directed coupled four-dimensional head hull still had positive
sampled uppers \(+.01385\) and \(+.00900\) on the original ray and
balanced boxes. On the balanced box, the fixed-head width-law witness
above explains a positive comparison for a large radial diagonal
allowance even with exact local support and arbitrary head-dependent
prices.

With \(c=.92\) and the spectral gap charge at the same sampled head,
the upper price on the 77-ring grid was \(-.00581\) with the first
weighted phase mean fixed, \(-.00748\) with the first two fixed, and
\(-.00864\) with the first four fixed. Each is a sampled support
comparison on a prescribed moment fibre. A search over the full
balanced first-head box that includes the charge found negative
feasible local width laws, with largest attained value
approximately \(-.00865\) at \(c=.92\). That search supplies a lower
bound on the relaxed maximum. The sign of a uniform upper on the
augmented moment body remains open.

    .venv/bin/python -B research/plurality-stability/check_three_cell_d900_width_graph_obstruction_0920.py

The checker reads the adjacent
[rational width law](three_cell_d900_width_graph_obstruction_0920.json).
