# Additive tilted variance in the direct comparison

The existing priced phase comparison bounds the first sine gain
from the actual radial profile. Two improvements preserve its
partition and balance hypotheses. A continuous first-gain estimate
uses the common first raw moment, the tilted mean and all three
coordinate variances. A positive contribution at the second tilt
then strengthens the comparison when that profile's second tilted
raw moment is sufficiently small.

[Priced phase comparison and first extraction](THREE_CELL_PRICED_PHASE_COMPARISON.md)
· [Second-tilt positive contribution, AP1–AP3](THREE_CELL_ADDITIVE_POSITIVE_EXTRACTION.md)

## A continuous first-gain floor

Let \(P\) have the first tilted width law, with
\(\mu=\mathbb EP-p_*\), \(m=|\mu|\), \(R=\mathbb E|P-p_*|^2\)
and \(V=R-m^2\). Put \(d_i=\mathbb E[P_i(1-P_i)]\).
Writing \(v_i=\operatorname{Var}(P_i)\) and using componentwise
squares, one has
\[
 d_i=\frac29+\frac{\mu_i}{3}-\mu_i^2-v_i,
 \qquad \sum_i d_i=\frac23-R.
\]
For a centered three-vector \(z\), the algebraic identity
\(\sum_i z_i^4=|z|^4/2\) gives
\(\|\operatorname{proj}_{\mathbf1^\perp}(z_i^2)\|=|z|^2/\sqrt6\).
Apply this first to \(z=\mu\) and then to
\(z=P-\mathbb EP\), using the triangle inequality under
expectation in the second application. It follows that
\[
 \big\|\operatorname{proj}_{\mathbf1^\perp}d\big\|
 \le \frac m3+\frac{m^2+V}{\sqrt6}
 =\frac m3+\frac R{\sqrt6}.
\]
Since \(0\le\mathbb E\sin(\pi P_i)\le4d_i\), the exact
first-power coefficient (FM1) satisfies
\[
 F\ge
 \frac94-16\left[\frac{(2/3-R)^2}{3}
                  +\left(\frac m3+\frac R{\sqrt6}\right)^2\right]
   -\frac{11}{4}R+\frac54m^2.                                    \tag{AV1}
\]
For \(R\le7/100\) we use the existing (CP2). Above that
point, subtract \(qV\) from the right-hand side of (AV1).
For fixed \(m\) the result is concave in \(R\), so it suffices
to check the two endpoints of the remaining raw interval.
At each endpoint it is a quadratic in \(m\), with coefficient
\(q-19/36\), linear coefficient \(-32R/(3\sqrt6)\) and
\(m\in[0,m^+]\). The checker tests the two endpoints and the
vertex when an interior minimum is possible. The accepted
gain is the maximum of this bound and the previous safe
bounds for the exact first-power coefficient. An additional
eighteen rational moment caps use the exact scalar envelope
and cross-label contraction (PT1)–(PT2).

[First moment functional](THREE_CELL_FIRST_SINE_MOMENTS.md)
· [Coupled first gain, CP2](THREE_CELL_COUPLED_PHASE_GAINS.md)

## Combined positive and negative budget

Use the positive variance contribution from (AP2) with the
directed floor \(\pi^2\mathbb ET\ge bV_2\) of (AP3), at the
stage's certified upper bound on \(R_2\). In the normalized
comparison, this adds
\[
                   \frac{12\rho}{5\pi} b                         \tag{AV2}
\]
to the degree-two phase coefficient. Indeed the scalar
comparison has the common factor \(\rho(1-\rho^2)/(2\pi)\).
Multiplying (AV2) by that factor gives
\(6b\rho^2(1-\rho^2)/(5\pi^2)\), as in (AP2).
The second negative Taylor reserve remains available at
the same time.

Before activation, the checker uses the larger of the usual
first bound and the PT8 bound. It activates (AV2) only if the
entire current first coefficient is no larger than the
directed (PT8) bound. All later first-coefficient increases
then come from (PT8). An earlier activated first coefficient
and second-tilt variance floor remain valid for the same
hypothetical adverse profile. This permits keeping previous
lower bounds while avoiding any second charge to the full
positive Taylor slack.

The finite comparison applies to arbitrary balanced
three-label radial profiles and supervises the same
sharp aligned-arc upper bound. The constant-width equality
theorem and dimension reduction give simplex uniqueness in
every admissible dimension.

## Replayed correlation interval

Nine rational slabs cover
\([763/1000,6113/8000]=[0.763,0.764125]\).
The fixed-field replays verify the exact adjoining endpoints
and bound the largest comparison norm by \(1.995761340<1.999\).
The preceding adjoining comparisons extend unrestricted
balanced three-cell simplex optimality and uniqueness to
every \(0<\rho\le6113/8000\).

A separate slab verifies the same comparison and equality
conclusion at the isolated rate \(\rho=153/200=0.765\),
with norm at most \(1.974683031\) after 55 gain updates.
Using the same continuous first bound and supplementary
moment rows without (AV2) stalls at this rate after
87 updates. The intervening open interval remains unresolved.

[Directed rate checker](check_three_cell_ellipsoidal_additive_phase.py)
· [Supplementary moment receipt](three_cell_additive_phase_moments.json)
· [Adjoining rate receipt](three_cell_ellipsoidal_additive_phase_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_additive_phase.py --verify-moments --workers 2
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_ellipsoidal_additive_phase.py --verify --workers 6
~~~
