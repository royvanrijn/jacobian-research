# The residual D900 frontier through .920

For the fixed physical D900 probes write
\(\beta_a=(x_a,y_a-x_a,-y_a)\). Order the labels at the first
probe and retain their order at the second. Throughout
\([.892,.920]\), the completed direct comparisons cover all
\(x_1\ge.138\) and all \(y_1\ge.142\), for every compatible
second head and every ordinary angular arrangement.
They also cover \(.124\le x_1\le.138,\ y_1\ge.140\).
[Western wedge](THREE_CELL_D900_FINAL_WESTERN_WEDGE_0920.md)
· [Far-west floor](THREE_CELL_D900_FAR_WEST_NEXT_0920.md)
· [Intermediate \(y_1\) boundary](THREE_CELL_D900_FAR_WEST_0920.md).

These comparisons define the original exact subdivision below.
The [remaining roots](#remaining-roots-after-the-compact-core-and-upper-strip-comparisons)
use the same numbering and impose the subsequent exclusions.
Shared boundaries may be sampled by both adjacent pieces.

| First coordinate | Upper bound on \(y_1\) |
| --- | ---: |
| \([10^{-100},.124]\) | .142 |
| \([.124,.138]\) | .140 |

In both polytopes \(x_1/2\le y_1\le2x_1\).
The [relative inner comparison](THREE_CELL_FIXED_D900_WIDTH_BASIN.md#a-larger-relative-inner-comparison)
now covers \(|\beta_1|\le10^{-98}\). It applies to arbitrary
balanced widths, including large excursions on small sets.
The proof bounds the exact one-sided Mehler norm on the
exceptional set and estimates its balance correction separately.
Since \(|\beta_1|^2\le6x_1^2\), the entire region
\(x_1\le10^{-99}\) falls inside it. The exterior search starts at
\(10^{-100}\), providing an explicit overlap band
\([10^{-100},10^{-99}]\). The overlap itself is covered by the
inner theorem. A continuous exterior certificate on all
remaining roots is open.

## A shared constraint on the second head

Use the weight \(w_\ell\) and energy \(E_\ell\) of (FB1).
The competitor must have \(X_r(p)\ge0\), so
\(E_\ell\le(2000/39)|\beta_1|^2\). The two physical probe
functionals are represented in \(L^2(w_\ell\,d\nu)\) by
\(\phi_a/w_\ell\). Project onto the ordinary-balanced scalar
space by subtracting their projections onto \(1/w_\ell\).
This gives a two-by-two reciprocal-row Gram matrix.
The directed replay bounds it above in positive semidefinite
order on all three rate slabs by
\[
        U=\begin{pmatrix}1.885&.212\.212&.945\end{pmatrix}.
\]
It uses the original degree-64 physical Laguerre coefficients
in both probe slots and the same lower rows as (FB1).

For each label the Gram inequality
\(2c^{\mathsf T}(\beta_{1i},\beta_{2i})-
c^{\mathsf T}Uc\le\int w_\ell|p_i-1/3|^2d\nu\)
holds for every \(c\in\mathbb R^2\). Maximization and summation
over the three labels give, with \(\mu=U_{12}/U_{11}\) and
\(\lambda=U_{22}-U_{12}^2/U_{11}\),
\[
 E_\ell\ \ge \frac{|\beta_1|^2}{U_{11}}
       +\frac{|\beta_2-\mu\beta_1|^2}{\lambda}.
\]
Combining both bounds on the same width law gives
\[
 |\beta_2-\mu\beta_1|^2
  \le \lambda\left(\frac{2000}{39}-\frac1{U_{11}}\right)|\beta_1|^2 .
 \tag{RF1}
\]
In particular a competitive second head shrinks with the first
head down to the overlap. This uses only competitiveness, so it
does not impose a right-contact derivative condition.

## Exact subdivision

The [checker](check_three_cell_d900_residual_frontier_0920.py)
generates the exterior roots without a numerical optimizer.
The first interval is the overlap above. Starting at \(10^{-99}\),
successive \(x_1\) upper boundaries grow by a factor of 16 until
\(.124\), followed by the last interval up to \(.138\).
The 84 bands are split by the rays \(y_1=(4/5)x_1\) and
\(y_1=(13/10)x_1\) and clipped to its cap. Every nonempty polygon
becomes a four-dimensional root. This gives 251 roots, including
three in the proved overlap. The second head starts with
\(-1\le x_2,y_2\le1\), which follows by ordinary balance and
Cauchy–Schwarz because \(\int\phi_2^2d\nu<9/2\).

Let \(u=y_1/x_1\). On each ray sector the convex function
\(\sqrt{2(1-u+u^2)}=|\beta_1|/x_1\) is bounded above by its
secant with both endpoint values rounded up rationally. For a
linear functional \(v\cdot(x_2,y_2)\), its dual norm on centered
label vectors is \(\sqrt{2(v_1^2+v_2^2+v_1v_2)/3}\).
By (RF1), the corresponding bound on
\(v\cdot((x_2,y_2)-\mu(x_1,y_1))\) is thus a homogeneous
affine row in the four original coordinates. Sixteen such rows
are retained jointly in each root. The full quadratic condition
(RF1) is also available for further contraction.

Further subdivisions intersect each parent with two complementary
closed halfspaces at their common splitting plane. Consistency
rows and prices apply to that same parent or child. On each
price leaf, evaluate the convex quadratic at the vertices of
the joint polytope. Screen a joint support row on all product
vertices first. If it holds throughout their convex hull, the
row can be discarded for that leaf. The exact matched pilot
kept all 16 vertices and the same charged upper of
\(.00348533402634205\), so its sixteen affine rows did not justify
joint enumeration. This value is specific to the historical
pilot. The initial exterior frontier has only the much coarser
uniform gain ceiling \(.077296\) from \(X_r\le2|\beta_1|^2\).
A complete exterior comparison needs directed prices or
maximizing tests on every surviving leaf.
[Exact matched benchmark](THREE_CELL_D900_JOINT_POLYTOPE_BENCHMARK.md).

## Remaining roots after the compact-core and upper-strip comparisons

The upper strips and western slices cover every ordered
first head with \(y_1\ge.125\) throughout \([.892,.920]\).
The lower and upper slices also cover all of original root 250,
including its boundary. In original root 249 the upper comparison
covers \(y_1\ge.0862\).
[Complete \(.125\) strip](THREE_CELL_D900_FAR_WEST_125_0920.md)
· [Root 250 floor](THREE_CELL_D900_RESIDUAL_ROOT250_FLOOR_0920.md)
· [Upper part of root 249](THREE_CELL_D900_RESIDUAL_ROOT249_UPPER_0920.md).

The origin-centered relative comparison covers
\(x_1\le4\cdot10^{-9}\). The exterior frontier starts at
\(3\cdot10^{-9}\). Intersect the original roots with
\[
           x_1\ge3\cdot10^{-9},\qquad y_1\le.125,
\]
discard root 250 and impose \(y_1\le.0862\) in root 249.
Exactly 22 nonempty roots remain, with original labels 228–249.
These retain all sixteen RF1 rows and all boundary points of the
residual domain. Any other previously proved conditional exclusion
still applies to the same candidate inside these roots.
[Origin-centered comparison (OC1)](THREE_CELL_D900_ORIGIN_CENTERED_INNER_0920.md).

The checker emits the active four-dimensional H-representations with
`--active-json`. The positive anchor ceiling and the need for a
complete comparison on these roots remain.

A matched benchmark replays all 18 flagged products from a scout
immediately below \(y_1=.125\). Every stored joint support
halfspace is redundant on those products. The largest charged
upper is below \(.001747493\) in tile 2880, where an exactly
realizable shared head still gives a positive fixed-price
expression before charging the band join. Its width law has
all widths below \(.735\), so the (AS9) purity gate is inactive.
[Exact matched benchmark](THREE_CELL_D900_FAR_WEST_120_JOINT_BENCHMARK_0920.md).


In the low part of root 249, six directed joint endpoint prices
at \(.892\) tighten the band join on their stated head products.
For example, the broad lower triangle reduces the uniform join
debit from \(.001568\) to \(.000294281\) on its second-head window.
The missing comparison on these products is the matching \(.920\)
price. [Joint left endpoint](THREE_CELL_D900_RESIDUAL_ROOT249_JOINT_LEFT_0892.md).

## A uniform upper from the left anchor

For an independently aligned profile let \(W_n\) be its Hermite
weights and \(a=.892\). Parseval gives \(\sum_{n\ge1}W_n=2/3\).
Its anchored value satisfies
\(\sum_{n\ge1}a^n W_n\le S_a(T)-1/3\). On the points \(x=a^n\),
the chord of the concave function \(x^{\log r/\log a}\) through
\(a^3,a^4\) lies above all the other sampled values. Its slope is
positive. Hence
\[
             \sum_{n\ge1}r^n W_n\le c_3 r^3+c_4 r^4 ,
\]
where \(c_3,c_4\) are the positive solution of
\(c_3+c_4=2/3\) and \(c_3a^3+c_4a^4=S_a(T)-1/3\).
This also holds at \(r=a\). The replay verifies that the
right side minus \(S_r(T)-1/3\) increases throughout the band
and ends below \(.020519\). It bounds all the residual roots
until stronger separate prices are available.
[Aligned bound at the left anchor](THREE_CELL_D900_EXTERIOR_0892.md).

## Alternating-shell gate

For a fixed tested shell selection, (AS9) is a necessary
linear width constraint on this same assignment. Its zeroth
moment condition makes both alternating tag masses \(M/2\).
Let \(s_i=\operatorname*{ess\,sup}p_i\). For any two chosen tags
\(i,j\), the impurity debit satisfies
\[
 4\delta_H\ge 2M(2-s_i-s_j).
\]
The covariance credit is bounded by
\((\arcsin r/\pi)M\) because the radial Markov row gives
\(\underline K M\le1\). A positive AS9 lower gain therefore
requires \(s_i+s_j>2-\arcsin r/(2\pi)\).
In particular, at or below .920 it needs a pair with summed
upper widths above 1.81. The exact shared-head diagnostic in the
lower western domain fails this condition for every pair.
It certifies no exclusion of that region. A shell cut on a
candidate whose two labels approach purity can still be tested
using its exact signed pressure and its own panel occupancies.
A numerical screen of the three most adverse sampled root-249
profiles found only one label approaching purity. The largest
sum of two upper widths was below 1.492 for the sampled profiles,
so the alternating-shell test did not yield a cut there.
[AS9](THREE_CELL_AUXILIARY_SHELL_BACKTRACKING.md#a-linear-width-constraint-for-actual-maximizers)
· [Exact residual profile](THREE_CELL_AS9_WESTERN_RESIDUAL_PROFILE_0920.md).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/check_three_cell_d900_residual_frontier_0920.py
~~~
