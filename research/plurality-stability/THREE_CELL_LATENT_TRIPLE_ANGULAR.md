# A common-latent three-slice angular loss

For an ordinary three-label partition of the Gaussian plane, let \(p_i(R)\)
be the width in turns of label \(i\) at physical radius \(R\). Let \(B_r(p)\)
be the independently aligned-arc envelope, formed by centering the arc of
width \(p_i(R)\) separately for each label and radius. This note bounds
\(B_r(p)-S_r(A)\) using three slices of the same ordinary coloring. It requires
neither balance nor a regularity assumption on the actual angular sections.
The bound uses the whole angular kernel.

## LT1. Exact common-latent bound

Write \(\sigma=\sqrt{1-r}\) and
\[
 X=\sqrt r Z+\sigma W_1,\qquad Y=\sqrt r Z+\sigma W_2,
\]
with \(Z,W_1,W_2\) independent standard planar Gaussians. Conditional on the
latent radius \(s=|Z|\) and angle \(\Theta\), the two receiving radii and
angle shifts are independent draws from
\[
 j_s(R,\theta)\,dR\,d\theta
 =\frac{R}{\sigma^2}
 \exp\left(-\frac{R^2+rs^2-2\sqrt r sR\cos(2\pi\theta)}
                  {2\sigma^2}\right)dR\,d\theta,
 \qquad -\tfrac12\le\theta<\tfrac12.
\]
Write this as \(\nu_s(dR)k_R(\theta)d\theta\). The latent angle is uniform
in turns, and \(k_R\) is symmetric decreasing on the circle. Expanding
the same construction with centered arcs instead of the actual slices
recovers \(B_r(p)\).

Choose a clipping radius \(h_R\in[0,1/2]\), which may also depend on \(s\),
and write
\[
 k_R=k_R^{\mathrm{sh}}+k_R^{\mathrm{rem}},\qquad
 k_R^{\mathrm{sh}}=(k_R-k_R(h_R))_+,\qquad
 k_R^{\mathrm{rem}}=\min(k_R,k_R(h_R)).
\]
Both terms are nonnegative and symmetric decreasing. Their pair
convolutions are symmetric decreasing by the layer-cake representation
and the monotonicity of the overlap of two centered arcs. Circular
Riesz rearrangement applied separately to each label then gives a
nonnegative deficit for every combination of the two kernels and every
radius pair. In particular we may retain only the short-short
contribution and only selected receiving radius groups. [Christ–Iliopoulou,
Theorem 1.1](https://arxiv.org/abs/1808.08368)

For radii with positive short mass, let
\(\eta_R=\int k_R^{\mathrm{sh}}\) and
\(\bar k_R=k_R^{\mathrm{sh}}/\eta_R\). For any three fixed such radii
\(R_1,R_2,R_3\), draw a uniform \(\Theta\) and three independent shifts
\(\delta_j\) with laws \(\bar k_{R_j}\). Let \(Y_j\) be the actual label at
\((R_j,\Theta+\delta_j)\). Put
\[
 U_{ji}=\bar k_{R_j}*1_{A_i(R_j)},\qquad
 V_{ji}=\bar k_{R_j}*1_{I_{p_i(R_j)}},
\]
where \(I_p\) is the centered arc of width \(p\). Define
\[
 M_{jk}=\sum_i\int V_{ji}V_{ki},\quad
 M_{123}=\sum_i\int V_{1i}V_{2i}V_{3i},\quad
 A_{jk}=M_{jk}-\Pr(Y_j=Y_k).
\]
For each \(j,i\) and any measurable \(E\) of angular length \(q\), circular
Riesz gives \(\int_E U_{ji}\le\int_{I_q}V_{ji}\). Consequently the
symmetric decreasing rearrangement of \(U_{ji}\) is weakly majorized by
\(V_{ji}\). Layer cake bounds the product of three \(U\) factors by the
product of their rearrangements. Replace each rearranged factor by the
corresponding \(V\) in turn, using weak majorization against the product
of the other two nonnegative symmetric decreasing factors. It follows
that \(\Pr(Y_1=Y_2=Y_3)\le M_{123}\).

The categorical identity
\[
 \sum_{j<k}1_{\{Y_j=Y_k\}}
 =1+2\,1_{\{Y_1=Y_2=Y_3\}}-1_{\{\text{all three distinct}\}}
\]
and the three pairwise rearrangement inequalities yield
\[
 \boxed{\quad \sum_{j<k}A_{jk}
 \ge \left[\sum_{j<k}M_{jk}-1-2M_{123}\right]_+ .\quad} \tag{LT1}
\]
The positive part is taken after integrating the angle shifts. The
shiftwise difference on its right can have either sign.

To integrate (LT1), the short mass of a radius group \(E\) is
\(m_E=\int_E\eta_R\,d\nu_s(R)\). Within \(E\) draw a radius according
to \(\eta_R\,d\nu_s(R)/m_E\). Three independent radii from one group
give its contribution \(m_E^2\mathbb E[\mathrm{RHS}(LT1)]/3\).
For a group \(L\) and two independent draws from a disjoint group \(H\),
write \(G\) for the expected right side. The three pairs give
\(2A_{LH}+A_{HH}\ge G\), where the pair deficits are averaged in their indicated
groups. The retained ordered-pair contribution to the conditional
deficit is at least
\[
 2m_Lm_H A_{LH}+m_H^2 A_{HH}
 \ge m_H\min(m_L,m_H)G. \tag{LT2}
\]
The expression is zero if either group has zero mass. Three distinct
disjoint groups give the coefficient \(2\min_{j<k}m_{E_j}m_{E_k}\).
For cheap evaluation in (LT2), with \(V_{L,i}\) and \(V_{H,i}\) denoting
the corresponding averages of \(V_{ji}\), one can use the lower estimate
\[
 G\ge\left[
 2\sum_i\int V_{L,i}V_{H,i}+
 \sum_i\int V_{H,i}^2-1-2\sum_i\int V_{L,i}V_{H,i}^2
 \right]_+ .
\]
Integrate the selected bound against \(s e^{-s^2/2}\,ds\).
The best among any finite set of measurable clipping and grouping choices
at each \(s\) is valid. These bounds draw from the same angular deficit,
so sums with other angular penalties require a separate allocation of
kernel mass.

## LT2. Overlap formula and exact cancellations

For deterministic shifts suppose the three centered-and-shifted arcs for
each label have common overlap and fit on the same real-line lift of the
circle. If \(p^j=p(R_j)\), the integrand before angular shift averaging is
\[
 \sum_{i=1}^3
 \left[
   \operatorname{med}_j(\delta_j+p_i^j/2)
  -\operatorname{med}_j(\delta_j-p_i^j/2)
 \right]-1. \tag{LT3}
\]
Indeed, for three overlapping intervals the sum of their three pair
intersection lengths minus twice their common intersection length
is the median right endpoint minus the median left endpoint. If
\(|\delta_j|\le h\), the conditions \(2h\le p_i^j\le1-2h\) suffice
for this argument, with zero-length intersections allowed.

For the opposite-transfer profile
\[
 p(R)=(b+x(R),b-x(R),b),\qquad b=1/3,
\]
the first two terms of the label sum are complementary and add
pointwise to \(2b\), by translation equivariance of the median.
The third is \(b\). Thus (LT3) vanishes exactly whenever the overlap
hypothesis holds. In particular it vanishes for both profiles stored in
[three_cell_compatible_polar_inputs.json](three_cell_compatible_polar_inputs.json)
when \(h\le1/15\), since all widths are in \([2/15,8/15]\).

The same mechanism eliminates the quadratic Taylor term for arbitrary
near-balanced infinitesimal width changes with fixed normalized clipping
kernels. For independent symmetric shifts of continuous bounded densities,
\(\mathsf M(\alpha)=\mathbb E\operatorname{med}_j(\delta_j+\alpha_j)\)
is odd and \(C^2\). Its first partial derivative is the probability that
the corresponding index is the median, by the Lipschitz bound and
almost sure absence of ties. Writing that probability as an integral
of products of the other two distribution functions against the density
of the given index supplies continuous second partial derivatives
by differentiation under the integral. The linear Taylor terms in
(LT3) cancel since the width changes sum to zero at each radius, and
oddness removes the quadratic terms. Thus for fixed radii and short
kernels with the overlap condition, the bound in (LT1) is
\(o(\epsilon^2)\) when all width changes are \(O(\epsilon)\).
This statement makes no uniform claim if the kernels vary with
\(\epsilon\).

## LT3. Positive equal-pair branch

Suppose \(p(R)=(x(R),(1-x(R))/2,(1-x(R))/2)\) on the selected groups.
Take one draw from \(L\) with \(x_1\le a\) and two draws from \(H\) with
\(x_2,x_3\ge a+8h\). Assume shifts have absolute value at most \(h\),
all \(H\)-widths are at least \(2h\), and all widths are at most \(1-2h\).
For label 1 the \(L\) arc is contained in the two \(H\) arcs since their
half-width differences are at least \(4h\) and the shift differences
are at most \(2h\). For both other labels the \(L\) arc contains the
two \(H\) arcs since its half-width difference is at least \(2h\).
The bound allows a zero width for label 1 in \(L\), interpreted as
a singleton of measure zero. The contained arcs and the two \(H\)
arcs meet the overlap and lift conditions in (LT3).

Let \(T=|\delta_2-\delta_3|\) and \(d=|x_2-x_3|\). The median
length for label 1 is the intersection length of its two \(H\) arcs.
For each remaining label it is the union length of the two \(H\)
arcs. Their sum minus one is exactly
\[
 \Xi(T,d)=2\max(T,d/4)-\max(T,d/2). \tag{LT4}
\]
It is nonnegative, equals \(T\) whenever \(T\ge d/2\), and thus has
strictly positive expectation if \(x_2=x_3\) and the short shifts
have nondegenerate densities.

Here is an explicit coefficient allowing unequal widths. Assume
\(24/25\le r<1\) and \(h=\sigma/(2\pi)\). Take disjoint measurable
\(L,H\subseteq[1-\sigma,1+\sigma]\) with \(x\le1/25\) on \(L\) and
\(3/10\le x\le17/50\) on \(H\). Also require the essential oscillation
of \(x\) on \(H\) to be at most \(h\). These widths satisfy the
nesting conditions of (LT4), since \(13/50>8h\), and each width
is at most \(1/2\). On \(1\le s\le1+\sigma/4\) and on the selected
radii, \(|R-\sqrt r s|\le5\sigma/4\), \(R\ge4/5\), and
\(\kappa \sigma^2=\sqrt r sR\in[3/4,13/10]\).
The joint short density is
\[
 j_s^{\mathrm{sh}}(R,\theta)=
 \frac{R}{\sigma^2}e^{-(R-\sqrt r s)^2/(2\sigma^2)}
 \left[e^{-\kappa(1-\cos(2\pi\theta))}
       -e^{-\kappa(1-\cos(2\pi h))}\right]_+.
\]
For \(|\theta|\le h/2\) this exceeds \(1/(25\sigma^2)\).
Indeed the first exponential prefactor without \(R/\sigma^2\)
exceeds \(2/5\), and the bracket is at least
\(e^{-13/80}-e^{-(3/4)(1/2-1/600)}>1/8\), using the
quadratic and quartic cosine bounds. The stated exponential
inequalities also follow from alternating Taylor bounds.
Over the entire support the density is at most \(6/(5\sigma^2)\).
Thus, where \(|J|\) denotes physical Lebesgue length,
\[
 \frac{|J|}{50\pi\sigma}\le m_J
 \le \frac{12h|J|}{5\sigma^2}\qquad(J=L,H).
\]
The marginal of the short shift averaged over \(H\) therefore has
density at least \(1/(60h)\) on \([-h/2,h/2]\). Use \(d\le h\)
and integrate \(T1_{\{T\ge h/2\}}\) on the square of these shifts.
Its unweighted integral is \(h^3/6\), yielding \(G\ge h/21600\).
The latent interval has mass at least \(\sigma/8\), since
\(s e^{-s^2/2}\ge1/2\) there. Multiplying in (LT2) proves
\[
 \boxed{\quad
 B_r(p)-S_r(A)\ge
 \frac{|H|\min(|L|,|H|)}{864000000\pi^3}.
 \quad} \tag{LT5}
\]
The width conditions restrict the two chosen groups only. This is
a comparison against the aligned-arc envelope. It says nothing
about how far that envelope lies above the simplex.

## Floating-point profile check

The numerical test evaluates the group-averaged lower estimate in
(LT2) for the two equal-pair fixtures and the two opposite-transfer
controls. It uses 12-point Gaussian quadrature on receiving radial
bins and latent subintervals, and an angular FFT on 512 points.
It selects among a fixed list of clipping widths and disjoint
radius groups at each latent quadrature point. The receiving
radial law is integrated in \(R^2/2\) and is cut off at 24.
The latent quadrature is cut off at \(s^2/2=10\).
These choices give numerical estimates of this particular loss,
without directed error bounds.

| Profile fixture | Rate | Integrated LT2 estimate |
| --- | ---: | ---: |
| Refined equal-pair, anchor .9613 | .97 | \(1.546\cdot10^{-7}\) |
| Refined equal-pair, anchor .9613 | .98 | \(1.826\cdot10^{-7}\) |
| Original equal-pair, anchor .963 | .97 | \(3.451\cdot10^{-7}\) |
| Original equal-pair, anchor .963 | .98 | \(4.036\cdot10^{-7}\) |
| Opposite-transfer control at .97 | .97 | \(8.30\cdot10^{-17}\) |
| Opposite-transfer control at .98 | .98 | \(4.05\cdot10^{-16}\) |

At 256 angular points the equal-pair estimates ranged from
\(1.512\cdot10^{-7}\) to \(3.958\cdot10^{-7}\).
The positive equal-pair estimates are smaller than the aligned
excesses for these profiles in the same rate tests. No independent
exclusion is obtained here. The opposite-transfer figures are
numerical zero at this scale. The exact cancellation above covers
the short clipping regime only.

Run the experiment from the repository root with NumPy and SciPy.
It reads the three existing fixtures
[three_cell_equal_pair_aligned_refined_inputs.json](three_cell_equal_pair_aligned_refined_inputs.json),
[three_cell_equal_pair_aligned_inputs.json](three_cell_equal_pair_aligned_inputs.json),
and [three_cell_compatible_polar_inputs.json](three_cell_compatible_polar_inputs.json).
```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B \
    research/plurality-stability/experiment_three_cell_latent_triple_angular.py \
    --angles 512
```

[Stored floating-point estimates](three_cell_latent_triple_angular_check.json)
