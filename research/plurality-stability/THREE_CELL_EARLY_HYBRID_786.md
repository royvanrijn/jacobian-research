# Five live sine gains at \(393/500\)

At \(r=393/500\) and relative reserve \(1/4000\), the adverse-width
bootstrap has the following directed gain activations. Each row
covers all amplitudes at its stated live spectral state.

| Stage | Sine gain | Small-amplitude cutoff | Ordinary priced boxes | Analytic boxes | Blended angular boxes |
|---:|---:|---:|---:|---:|---:|
| 6 | \(3/2\) | \(37/200\) | 301 | 39 | 0 |
| 11 | \(9/5\) | \(37/200\) | 783 | 46 | 0 |
| 15 | \(2\) | \(37/200\) | 783 | 46 | 0 |
| 20 | \(11/5\) | \(37/200\) | 783 | 46 | 0 |
| 26 | \(12/5\) | \(201/1000\) | 209 | 19 | 37 |

The first four activations use the balanced tilted resolvent and
the directed priced sine comparison. Their upper bounds are
below \(2.234489924\), \(2.227119377\), \(2.232027771\), and
\(2.242386064\). At stage 26 the scalar price \(17/4\) bounds
the tilted raw moment by \(0.142799\) on the small-amplitude
branch. The 209 inherited priced cells are below \(2.249935437\).
The remaining cells use analytic inequalities or the joint
signed angular and modal comparison below. Together they
partition the complete normalized high-amplitude root.

## Signed support on the 37 outer boxes

In the notation of the [signed angular and modal comparison](THREE_CELL_SIGNED_MODAL_TERMINAL.md),
let \(J_q=qV-F\), \(\lambda=r/(2\pi)\), and \(\theta=141/200\).
For a hypothetical adverse profile with \(J_q\ge0\), the
upper bound in SM1 and SM2 remains nonnegative after adding
\(tJ_q\) for any \(t\ge0\). The live stage enclosures give
\(f_1\le841/500\), \(\delta\ge4/5\), and \(N\ge(3/10)V\).
The last estimate applies the original SR23 negative
remainder to the same tilted raw and mean caps. Thus the
quantity
\[
  U|a|^2-\frac45\|z-ag\|_H^2+\gamma(q_{\rm eff}V-F)
\]
must also be nonnegative, where
\[
  \gamma=\lambda\theta+t,\qquad
  q_{\rm eff}=
  [\lambda(841/500-(1-\theta)3/10)+tq]/\gamma .
\]
This retains the actual first sine functional and the
adverse modal energy for the same widths. It uses no
additional copy of either angular allocation.

For each box, use one fixed \(t\in\{1/8,1/2,2\}\) and one
fixed dyadic tuple of prices. The sine and mean squares use
their tangents as in the priced sine comparison. The
coercive term contributes a negative raw \(H\)-norm price
\(4/(5\gamma)\) and the signed linear field
\(8a\cdot g z/(5\gamma)\). The constant in the centered
field is included in the ordinary balance price. Its
polynomial part uses directed Gaussian quadrature.
Charge the two exact moments, the known norm and raw
bounds, and the interval sine coordinates with their
appropriate endpoint prices.

Before taking the pointwise maximum, the price-adjusted
integrands are affine in the modal vector \(a\).
The scalar quadratic coefficient outside the integral
may have either sign. Keep a nonnegative coefficient as
a convex quadratic and majorize a negative one by its
tangent at the cell's center. It suffices to check the
four radial corners of the modal cell and the
intersection of its two outer tangents. The convex hull
of these five vectors contains the full polar cell.
The same price applies at all five vectors.
The ordinary, analytic and blended cells use the
original rational cover, with no subdivisions.

The checker reconstructs the live spectrum from the
beginning and matches each retained support to the
current state before using it. This checkpoint excludes
failures of the five stated coefficient inequalities on
their adverse sets. A separate live continuation reaches stage 31,
where the first tilted raw moment is below \(0.229329634\).
The checkpoint does not certify a terminal endpoint
comparison at \(393/500\).

[Directed checkpoint](check_three_cell_early_hybrid_786.py) ·
[Exact receipt](three_cell_early_hybrid_786_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_early_hybrid_786.py --workers 3
~~~
