# Joint continuum support for the signed angular observations

The [.920 signed gamma split](THREE_CELL_SIGNED_ANGULAR_GAMMA_SPLIT.md)
uses a weighted mean and two centered finite-row observations
for each harmonic of a label. The joint width support now
allows these observations together with the original D900
head and the residual moments. Every term in the support
query uses the same balanced three-label width profile.

## Finite row weights in the existing support

Use \(c_j,b_j,D,M\) from the signed gamma split for the
given harmonic. Thus \(f_j=\sqrt{c_j}b_j\),
\(D=\sum_j c_j b_j\) and \(M=\sum_j c_j\).
For a rational coefficient column \(v\), the centered
observation on \(u\) is
\[
  Y(u)=\int u(t)\sum_j c_j b_j(t)
    \left(\frac{v_j}{\sqrt{c_j}}-
          \frac{\sum_k v_k\sqrt{c_k}}{M}\right)d\nu(t).
\]
Its response is an exact finite linear combination of the
already integrated gamma densities. Add that combination
to the coefficient of the selected label and harmonic in
the [joint observer support](check_three_cell_d900_joint_observer_support.py).
The ordinary balance term and the pointwise width triangle
are the same as in the
[directed observer proof](THREE_CELL_D900_SHARED_PRICE_RESIDUAL.md#continuum-support-on-the-augmented-head).

The same linear combination gives the directed endpoint
values and the radial derivative bound. For the width
mesh and radial cutoff, the absolute coefficients
multiply the finite gamma mass and its exact upper
incomplete-Gamma tail. There is no omitted polar tail
for the spectral observation. The residual observers,
when also present, retain their own tail bounds.

## Strict joint restriction on four angular features

Take label one, and write \(Z_1,Z_2\) for its two
normalized centered sine means. Write \(Y_1,Y_2\) for
its leading centered observations from harmonics one and
two respectively. The checker verifies the universal
support inequality at .920
\[
 -Z_1+Z_2+\tfrac14Y_1-\tfrac14Y_2 < .20422587.
\]
This test prices the full width triangle, so the support
bound is valid for measurable balanced width profiles.

The [exact two step laws](three_cell_signed_angular_joint_support_0920.json)
give a gap for a product of the two harmonic projections.
For each law the supplied scalar \(p\) is the
first label's width and the other two widths are
\((1-p)/2\). The replay verifies ordinary balance exactly.
The pair \((Z_1,Y_1)\) from the first law and
\((Z_2,Y_2)\) from the second law are both attained in
their individual projections. On the combined four-vector
the same affine expression is greater than \(.37913570\).
Thus the product of those two projections contains points
excluded by the directed same-profile support.

    OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_signed_angular_joint_support_0920.py

The checker evaluates the two laws directly by incomplete
Gamma panel integrals. The support query uses the new
spectral response path in the existing continuum evaluator.
