# Adjoining profile-sensitive comparison through 12249/16000

The regular three-cell simplex uniquely maximizes Gaussian noise stability among balanced partitions at every correlation in
\[
 [1531/2000,12249/16000]=[0.7655,0.7655625].
\]
The lower endpoint is already covered by the polynomial second-tilt comparison. The adjoining interval thus gives unrestricted optimality and uniqueness for \(0<\rho\le12249/16000\) in every admissible dimension.

[Priced sine comparison](THREE_CELL_PROFILE_SINE_COMPARISON.md) · [Polynomial second-tilt comparison](THREE_CELL_ADDITIVE_POSITIVE_EXTRACTION.md#correlation-extension-with-the-polynomial-floor)

## Common interval ellipsoid

At each stage use the full row and the centered modal ellipsoid for the entire closed correlation interval. The balance density \(dn=2y e^{-(1-\rho^2)y^2}dy\), projected mode, row norm, center and amplitude caps are computed for this interval. In the support oracle the same directed interval for \(\rho\) enters the radial factors and the tail masses. The polynomial second-tilt floor retains its original activation guard.

Use the first-sine support formula at \(\rho\in[1531/2000,12249/16000]\) with every coefficient enclosed uniformly. When the cutoff \(A_0\) comes from an unconditional low-raw branch, it suffices to check
\[
  (1+h^2)A_0^2\sup(w_1/W)\le R_0 ,
  \qquad F\ge qV\quad\text{for }R\le R_0
\]
using the stage's mean cap. For the second support use the inherited projected first-mean bound \(|\mu_1|\le C_1 A\) instead. For \(0\le A\le A_0\) apply the old sine bound with
\[
  R\le(1+h^2)A_0^2\sup(w_1/W),\qquad
  |\mu_1|\le\min(m^+,C_1 A_0).
\]
Here \(m^+\) is the uniform stage cap. This last branch only applies to small amplitudes. The analytic exclusions on the complementary amplitude interval use the original stage bounds.

One optional analytic exclusion uses
\[
 \sin(\pi x)\le\frac{\sqrt3}{2}+\frac{\pi}{2}(x-1/3)-3(x-1/3)^2
 \qquad(0\le x\le1).
\]
For \(x_t=(1-t)/3+tx\), the quantity \(\min(x_t,1-x_t)\) is at least \((1-t)/3\). Taylor's integral remainder thus gives quadratic coefficient at least \(9(\sqrt3/2-\pi/6)>3\). Summing this bound gives \(\sum_i s_i\le3\sqrt3/2-3R\). This allows directed rejection of an outer box using its lower sine endpoints. All three labels continue to share the same ordinary balance and row-norm constraint.

## Full coverage

| Stage, zero-based | Sine gain \(q\) | Amplitude cutoff \(A_0\) | Priced boxes | Analytic boxes | Largest directed upper bound |
|---:|---:|---:|---:|---:|---:|
| 7 | \(9/5\) | \(3/20\) | 133 | 28 | 2.248834653 |
| 17 | \(5/2\) | \(14/125\) | 158 | 38 | 2.246423368 |

At stage 7 the raw and mean caps are \(0.230814734\) and \(0.137737158\). The unconditional cutoff is \(R_0=31/200\). At stage 17 the caps are \(0.165059838\) and \(0.112605171\), with the projected small-amplitude branch supplying the cutoff. The support stages retain each proved \(F\ge qV\) for the hypothetical adverse profile in subsequent stages. Separate negative reserves are recomputed while the first and second positive budgets keep their protected allocation.

Both support roots are the full sine cube times the normalized complementary amplitude and direction intervals. Each exact box is accounted for by a directed priced bound or an analytic exclusion. Pairwise disjoint interiors and total rational volume one give full coverage including every boundary point. There are no unresolved boxes in either root. The full fixed comparison uses 27 gain updates, and the final finite norm plus its tail is at most \(1.985625717\). This excludes nonconstant widths by the aligned-arc comparison. The inherited angular equality and dimension reduction yield the stated simplex uniqueness.

[Directed interval checker](check_three_cell_profile_sine_interval.py) · [Exact interval receipt](three_cell_profile_sine_interval_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_interval.py
~~~

## Wider adjoining interval through 3063/4000

A second direct comparison covers the entire interval
\[
 [1531/2000,3063/4000]=[0.7655,0.76575].
\]
The three support certificates use the same interval-specific modal comparison throughout.

| Stage, zero-based | Sine gain \(q\) | Amplitude cutoff \(A_0\) | Priced boxes | Analytic boxes | Largest directed upper bound |
|---:|---:|---:|---:|---:|---:|
| 7 | \(9/5\) | \(3/20\) | 133 | 28 | 2.242162289 |
| 18 | \(12/5\) | \(49/500\) | 218 | 48 | 2.244187687 |
| 28 | \(53/20\) | \(57/500\) | 265 | 50 | 2.249940487 |

The first two supports use unconditional low-raw cutoffs \(31/200\) and \(51/1000\), respectively. The last uses the projected mean bound on the small-amplitude branch. Twenty of its priced boxes are replayed with the verifier's finer radial and simplex grids. The three dyadic root covers have no unresolved leaves. The final finite norm plus its tail is below \(1.987276634\) after 35 gain updates, so the profile comparison is strict for every nonconstant balanced width profile throughout this closed interval. In combination with the existing lower comparisons, this gives unrestricted simplex optimality and uniqueness for \(0<\rho\le3063/4000\).

[Exact wider interval receipt](three_cell_profile_sine_interval_to76575_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_interval.py --receipt research/plurality-stability/three_cell_profile_sine_interval_to76575_verification.json.xz
~~~

## The adjoining interval through 383/500

The direct comparison also covers
\[
 [3063/4000,383/500]=[0.76575,0.766].
\]
The three support certificates apply to the interval-specific modal comparison.

| Stage, zero-based | Sine gain \(q\) | Amplitude cutoff \(A_0\) | Priced boxes | Analytic boxes | Largest directed upper bound |
|---:|---:|---:|---:|---:|---:|
| 7 | \(9/5\) | \(3/20\) | 133 | 28 | 2.242007229 |
| 18 | \(12/5\) | \(49/500\) | 218 | 48 | 2.243900168 |
| 28 | \(53/20\) | \(57/500\) | 290 | 52 | 2.249959244 |

The first two supports use unconditional low-raw cutoffs \(31/200\) and \(51/1000\). The third uses the projected mean bound on the small-amplitude branch, with sixteen priced boxes checked by fine quadrature. There are no unresolved leaves in any root. The final norm plus tail is at most \(1.954323825\) after 36 gain updates. This extends unrestricted simplex optimality and uniqueness to every \(0<\rho\le383/500\).

[Exact adjoining interval receipt](three_cell_profile_sine_interval_to766_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_interval.py --receipt research/plurality-stability/three_cell_profile_sine_interval_to766_verification.json.xz
~~~

## The adjoining intervals through 3069/4000

Five closed comparison slabs cover \([383/500,3069/4000]\).

| Interval | Support stages | Gain updates | Final norm plus tail |
|---|---:|---:|---:|
| \([383/500,613/800]\) | 7, 18, 28 | 36 | 1.992278017 |
| \([613/800,1533/2000]\) | 7, 18, 28 | 37 | 1.961742771 |
| \([1533/2000,3067/4000]\) | 7, 18, 28 | 37 | 1.998911984 |
| \([3067/4000,767/1000]\) | 7, 16, 26 | 37 | 1.944672833 |
| \([767/1000,3069/4000]\) | 7, 16, 26 | 37 | 1.974094050 |

The sine gains are \(9/5,12/5,53/20\) in each slab. The late supports have respectively 314, 282, 317, 331 and 343 priced boxes and 53, 47, 51, 51 and 51 analytic boxes. Respectively 25, 13, 16, 20 and 27 late boxes use the finer radial and simplex quadratures. The exact cover test verifies every root, including the absence of unresolved boxes. The combined lower interval extends unrestricted simplex optimality and uniqueness to every \(0<\rho\le3069/4000=0.76725\).

[Exact adjoining interval receipt](three_cell_profile_sine_interval_to76725_verification.json.xz)

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python research/plurality-stability/check_three_cell_profile_sine_interval.py --receipt research/plurality-stability/three_cell_profile_sine_interval_to76725_verification.json.xz --workers 5
~~~
