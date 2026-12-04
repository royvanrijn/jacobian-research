# Ordered strips cannot persist in exterior chains of three-cell maximizers

Fix \(0<r<1\). An escaping translated-window limit of a balanced
planar Gaussian noise-stability maximizer cannot be a stationary
one-dimensional partition with three consecutive intervals of distinct
labels. It also cannot have four successive intervals, with one common
label on the two outer half-lines and the other two labels on the inner
intervals. The exclusion extends to nonstationary scale-linked limits.
The same arguments allow disjoint groups of labels shared uniformly
on the successive intervals. Once every label is present in one
chart, the inward chain stays at positive Gaussian label distance
from this grouped strip class for all sufficiently late charts.

The mechanism is convexity of the stability of ordered intervals
as a function of their Gaussian boundary quantiles. A stationary
strip has the smallest priced stability of its ordered family.
The prescribed balanced central maximizer supplies a lower bound
on all escaping window energies, which is incompatible with the
stationary strip comparison.

## Convexity in the ordered boundary quantiles

Write \(\sigma=\sqrt{1-r^2}\), let \(\phi,\Phi\) be the standard
scalar Gaussian density and distribution function, and let \(p_\sigma\)
be the centered Gaussian density with standard deviation \(\sigma\).
Take \(m\ge2\) disjoint successive intervals with label order
\(\ell_1,\ldots,\ell_m\), given by the boundaries
\[
    a_0=-\infty<a_1<\cdots<a_{m-1}<a_m=\infty .
\]
Either all labels are distinct, or the first and last labels coincide
and all the other labels are distinct from each other and from the
shared outer label. In the latter case assume \(m\ge4\).
Write \(u_j=\Phi(a_j)\), with \(u_0=0\) and \(u_m=1\).
The interval masses are \(u_j-u_{j-1}\); sums of the corresponding
interval masses give the label masses. Use \(V(u)\) for their noise
stability, and \(F_\beta(u)\) for this stability less twice the fixed
price vector paired with the label masses.

The derivative \(\frac12\partial_{u_j}V\) is the score difference
of the label on the left and the label on the right at \(a_j\).
Indeed moving this endpoint increases the first label's mass and
decreases the second label's by the same amount. Differentiating the
two symmetric endpoints of each joint Gaussian probability gives
the factor two. Let
\(d_j=e_{\ell_j}-e_{\ell_{j+1}}\), using unit label vectors.
The full label vector of the ordered intervals is
\(e_{\ell_m}+\sum_l d_l1_{(-\infty,a_l)}\). The conditional Gaussian at
\(a_j\) has mean \(r a_j\) and standard deviation \(\sigma\),
so the contrast in this derivative is
\[
 d_j\cdot e_{\ell_m}
       +\sum_{l=1}^{m-1} (d_j\cdot d_l)
                              \Phi((a_l-r a_j)/\sigma).
\]
Call two distinct boundaries neighbors if \(d_j\cdot d_l=-1\).
Every other pair of distinct boundaries has dot product zero.
For all-distinct labels the neighbors form a path.
For repeated outer label they form a cycle, including the edge
between the first and last boundaries, and every boundary has
exactly two neighbors. In both cases \(d_j\cdot d_j=2\).

Let \(M_{jl}=p_\sigma(a_l-r a_j)/\phi(a_l)\) be the scalar Mehler
kernel at these boundaries. Detailed balance makes it symmetric.
Differentiating \(V\) again gives \(B=\frac12D^2V\):
\[
 \begin{split}
 B_{jj}&=2(1-r)M_{jj}
       +r\sum_{l:\ l\ \mathrm{neighbor\ of}\ j}
          M_{jl}\frac{\phi(a_l)}{\phi(a_j)},\\
 B_{jl}&=-M_{jl}\quad(j,l\text{ neighbors}),\qquad
 B_{jl}=0\quad(j\ne l\text{ not neighbors}).
 \end{split}                                               \tag{OS1}
\]
The diagonal entry includes both the observation displacement
and the change in the corresponding source boundary.
Differentiation in \(u_l\) divides the conditional density by
\(\phi(a_l)\).

For each neighboring pair \(j,l\), assign
\((1-r)M_{jj}\) from boundary \(j\) and
\((1-r)M_{ll}\) from boundary \(l\) to their shared block.
At most two neighbors use each boundary, so any remaining
diagonal terms are nonnegative. Put \(A=M_{jj}\), \(D=M_{ll}\),
\(C=M_{jl}\), \(\alpha=\phi(a_j)\), and \(\eta=\phi(a_l)\).
The block supported on that pair is
\[
 \begin{pmatrix}
 (1-r)A+rC\eta/\alpha &-C\\
 -C&(1-r)D+rC\alpha/\eta
 \end{pmatrix}.                                            \tag{OS2}
\]
The Gaussian kernel formula gives \(AD>C^2\) at distinct finite
boundaries, since \(C^2/(AD)=\exp(-r(a_j-a_l)^2/\sigma^2)\).
The determinant in (OS2) is therefore strictly greater than
\[
    \big((1-r)^2+2r(1-r)+r^2-1\big)C^2=0.
\]
Here the middle term uses
\(A\alpha/\eta+D\eta/\alpha\ge 2\sqrt{AD}>2C\).
The diagonal entries are positive. Thus each block is positive
definite on its two coordinates. For \(m=2\) there are no
blocks, and the single diagonal in (OS1) is strictly positive.
For \(m>2\) every boundary occurs in a block, so \(B\) is
positive definite. Since the price term is affine in \(u\),
\(F_\beta\) is strictly convex on \(0<u_1<\cdots<u_{m-1}<1\).

For a stationary strip, the labels on either side of each
finite boundary tie after subtracting prices. This follows
by continuity of the adjusted scores and the winner
inequalities on the two adjacent open intervals. Consequently
all first derivatives of \(F_\beta\) vanish there, and such a
strip minimizes \(F_\beta\) over its ordered family.

## Comparison with the balanced central partition

Now let \(A\) be an actual balanced planar three-cell maximizer
and let \(\beta\) be its centered prices. For a translated-window
limit \(B\), use the priced energy
\[
       \mathscr F(B)=\langle B,T_r B\rangle
                                -2\beta\cdot\int B\,d\gamma_2 .
\]
The translated energy bound implies
\(\mathscr F(B)\ge S_r(A)+c_A\) for some \(c_A>0\)
in every physical window of every escaping chart chain.
The bound uses Gaussian compactness and holds also for
fractional local weak limits.
[Escaping-window energy floor, TD8](THREE_CELL_TRANSLATION_DEGREE_AND_UNBOUNDEDNESS.md#the-energy-floor-for-limiting-exterior-chains)

Suppose \(B\) is a stationary ordinary profile in either
of the stated strip classes. It is constant in the
longitudinal coordinate, so its planar priced energy
equals the scalar priced energy of its transverse intervals.
Compare with a partition of the same interval order and all
label masses equal to \(1/3\). With distinct labels use three
equal interval masses. With a repeated outer label use the
successive interval masses \(1/6,1/3,1/3,1/6\).
The price term of the balanced comparison is zero and its
stability is at most \(S_r(A)\) by maximality. The convex
minimization just proved gives \(\mathscr F(B)\le S_r(A)\),
a contradiction.

## Uniform mixtures on ordered intervals

The convex comparison extends to intervals filled with disjoint
groups of labels. Within each group \(G\), use the fixed
probability vector \(v_G=|G|^{-1}\sum_{i\in G}e_i\). Different
groups are disjoint. List them successively with all groups
distinct, or with only the first group repeated at the end.
Allow also a two-group order with one repeated group.

Use \(v_{\ell_j}\) in place of \(e_{\ell_j}\) in the derivative
calculation, and put \(d_j=v_{\ell_j}-v_{\ell_{j+1}}\).
The diagonal of the Hessian divided by two now equals
\((1-r)\|d_j\|^2 M_{jj}+r\sum_{l\ne j} w_{jl}M_{jl}
\phi(a_l)/\phi(a_j)\), and the off-diagonal entry is
\(-w_{jl}M_{jl}\), where \(w_{jl}=-d_j\cdot d_l\ge0\).
Each group has disjoint support from the others, so the only
nonzero contributions to \(w_{jl}\) come from a shared group
crossed with opposite signs. Each of the two groups at
boundary \(j\) is shared with at most one other boundary.
Hence \(\sum_{l\ne j}w_{jl}\le \|d_j\|^2\).
For two groups with one repeated, the two boundaries share both
groups, but both contributions are negative before taking the
minus sign, so the same bound holds. Allocate
\((1-r)w_{jl}M_{jj}\) to each corresponding pair in the diagonal.
Each pair block is (OS2) multiplied by \(w_{jl}\), with
nonnegative diagonal terms left over. The stability, and
therefore the priced stability, is convex in the boundary
quantiles.

At a stationary profile, all labels of a supported group tie
for the largest adjusted score. At a finite boundary the
adjacent groups also tie by continuity. The derivative with
respect to the boundary quantile is their difference of
average adjusted scores, so it vanishes. The stationary profile
thus minimizes the priced energy among the profiles of its
group order. For a comparison assign to each group the total
mass \(|G|/3\), split between both endpoints for a repeated
outer group. Uniform sharing makes the three label masses
equal to \(1/3\). The priced energy of this comparison equals
its stability. The supremum over balanced simplex-valued
profiles equals the ordinary optimum: the positive compact
Mehler operator makes the energy weakly continuous on the
weakly compact fractional feasible set, and strict positivity
makes it strictly convex. Any nonordinary assignment can be
split into two distinct feasible assignments by transferring
two labels with opposite signs between equal-measure subsets
of a set on which both labels have a positive margin. Thus
a maximizing fractional assignment must be ordinary.
[Ordinary attainment of the fractional bound](THREE_CELL_SIMULTANEOUS_FIRST_MOMENT_ENVELOPE.md#a-finite-strict-comparison-outside-the-local-simplex-neighborhood)

Consequently the energy of a stationary grouped strip
containing all three labels is at most \(S_r(A)\),
contradicting (TD8). A single uniform group containing all
three labels is already a balanced fractional reference and
satisfies the same exclusion.

## Repeated ordinary orders need a different argument

The convexity calculation does not extend to every repeated
ordinary word. At \(r=4/5\), use the order \(0,1,0,2,0\)
and finite boundaries \((-13/10,-6/5,-11/10,1/10)\).
In general the half Hessian in boundary quantiles is
\[
 B_{jk}
   =(d_j\cdot d_k)M_{jk}
       -\mathbf 1_{j=k}\,r\sum_l
                   (d_j\cdot d_l)M_{jl}\frac{\phi(a_l)}{\phi(a_j)}.
\]
This follows by differentiating the same first-variation
formula as for (OS1), with the score evaluation point and
the boundary positions differentiated together.
For the direction \((-2,-2,0,-1)\), the directed checker
gives \(v^{\mathsf T}Bv<-4/25\). Affine price terms have
zero Hessian and cannot restore convexity. This example
tests the unconstrained ordered quantile family. It gives
no stationary escaping chart.

## Arbitrary one-dimensional binary grouped profiles on \([3/4,947/1000]\)

Fix \(3/4\le r\le947/1000\) and an actual balanced planar
maximizer \(A\). No stationary one-dimensional exterior chart
with all three labels present can consist of a uniformly
shared pair against the third label. The two phases may each
occupy infinitely many intervals. In particular, a common
support continuum in the degree-one reduction at these
correlations must produce an ordinary stationary profile.
[Continuum reduction and the fractional alternative](THREE_CELL_SCORE_DEGREE_AND_JUNCTION_ORIENTATION.md#a-common-support-continuum-forces-a-one-dimensional-stationary-chart)

After relabeling write the proposed chart as
\(B=(g/2,g/2,1-g)\), with \(g\) an indicator on the line and
both phases of positive measure. The two shared labels
have identical scores and tie on the shared set, so that
the centered prices are \((b,b,-2b)\). Set
\(\theta=2/3+2b\) and \(\sigma=\sqrt{1-r^2}\).
Stationarity says \(T_rg\ge\theta\) on \(\{g=1\}\) and
\(T_rg\le\theta\) on \(\{g=0\}\). As the kernel is strictly
positive, both phases imply \(0<\theta<1\).

Write \(p(q)=\int g(q+x)\,d\gamma_1(x)\), and let
\(P_\sigma g(q)=\int g(q+\sigma x)\,d\gamma_1(x)\).
Among sets with a given unit-width Gaussian mass about \(q\),
the centered interval maximizes the mass at width \(\sigma\).
The ratio of the two centered Gaussian densities decreases
with distance from \(q\); subtract its value at the interval's
edge and compare the integrals on each side of the edge.
Thus \(P_\sigma g(q)\ge\theta\) forces
\[
              p(q)\ge a_r(\theta),\qquad
       a_r(z)=2\Phi\!\left(\sigma\Phi^{-1}\big((1+z)/2\big)\right)-1.
                                                               \tag{OS4}
\]
Use \(T_rg(x)=P_\sigma g(rx)\) at a point in the shared
phase. At a point in the other phase the same bound on \(1-g\)
gives \(p(q)\le1-a_r(1-\theta)\). The two witness points
may be different. Since \(p\) is continuous and
\(a_r(z)\le z\), some translate has
\[
                         a_r(\theta)\le p(q)\le1-a_r(1-\theta).
\]

Put \(J_r(p,p)=\mathbb P(X\le\Phi^{-1}(p),Y\le\Phi^{-1}(p))\)
for a scalar Gaussian pair of correlation \(r\).
The priced energy of the translate with mass \(p=p(q)\)
is \(2\theta-1/3+\tfrac32(\langle g_q,T_rg_q\rangle-2\theta p)\),
where \(g_q=g(q+\cdot)\). Expanding the label vector gives
this equality. Borell's inequality bounds the energy above by
\[
          F_{r,\theta}(p)=2\theta-\tfrac13
                         +\tfrac32\big(J_r(p,p)-2\theta p\big).
                                                               \tag{OS5}
\]
The function \(J_r(p,p)\) is convex in \(p\) since its
derivative is \(2\Phi(\sqrt{(1-r)/(1+r)}\,\Phi^{-1}(p))\).
Therefore the maximum of (OS5) on the mass interval in
(OS4) is attained at one of its two endpoints.
[Borell's inequality in Mossel–Neeman, Theorem 1.1](https://arxiv.org/abs/1210.4126)

To restrict \(\theta\), use the global supporting bound
(VV8) from the balanced mass vector. The bound extends
to boundary targets by continuity: relabeling an arbitrarily
small Gaussian mass changes the energy by at most twice
that mass, and this supplies approximation of partitions
between approaching quota vectors. Comparing first with
the all-singleton quota and then with the two equal masses
on the shared labels gives
\[
 \begin{split}
 \theta&\ge\tfrac23-\tfrac12\big(1-S_r(T)-2(1-r)/3\big),\\
 \theta&\le\tfrac23+\tfrac12+\arcsin(r)/\pi-S_r(T)-(1-r)/6 .
 \end{split}                                                    \tag{OS6}
\]
Here \(S_r(A)\ge S_r(T)\), where \(T\) is the simplex, and
the two-mass optimum is the binary halfspace value.
For a tighter upper price bound let \(w=7/8\) and compare
with quota \((w/2,w/2,1-w)\). Borell separately on its three
labels supplies an upper bound at this quota. The resulting
third constraint is
\[
 \theta\le \tfrac23+
 \frac{2J_r(w/2,w/2)+J_r(1-w,1-w)-S_r(T)
             -\tfrac32(1-r)(w-2/3)^2}{3(w-2/3)} .               \tag{OS7}
\]
[Supporting bound for the volume value, VV8](THREE_CELL_VOLUME_VALUE_DERIVATIVES.md#strong-convexity-across-positive-masses)

The directed checker establishes that the two endpoint values
of (OS5) are each smaller than \(S_r(T)-1/1000\) on the band
for all prices allowed by (OS6) and (OS7). It bisects closed
rectangles in \((r,\theta)\), discards those separated from
the allowed price range, and bounds both endpoint values on
each remaining rectangle. The exact diagonal Gaussian formula is
\[
 J_r(p,p)=p^2+\frac1{2\pi}\int_0^{\arcsin r}
       \exp\!\left(-\frac{\Phi^{-1}(p)^2}{1+\sin t}\right)dt .
\]
This follows by integrating the bivariate Gaussian density
derivative in correlation. For \(\Phi^{-1}(p)^2\le2\) the
function of \(\sin t\) in the integrand is concave, so Jensen
gives an upper bound using the mean
\((1-\sqrt{1-r^2})/\arcsin r\). The checker uses monotone
right-endpoint sums with 256 exact panels for the quota
bound and where a sharper endpoint bound is needed. It
proves 379 price exclusions and 1221 energy rectangles.
The certified translate contradicts the escaping-window
floor (TD8), which holds in every fixed translate of \(B\).

[Directed grouped exterior checker](check_three_cell_grouped_exterior.py)

    .venv/bin/python -B research/plurality-stability/check_three_cell_grouped_exterior.py

The exclusion also separates sufficiently late charts of
an inward chain from the entire one-dimensional grouped class.
Assume all labels are present in one chart. The recurrence
below gives a uniform positive lower bound on their masses in
subsequent charts. If a sequence of late charts approached
the grouped class in \(L^1(\gamma_2)\), pass to a subsequence
with the same grouping and convergent axis directions.
After aligning the axes, the local weak limits of the
approximate profiles are of the form \((g/2,g/2,1-g)\) for
a simplex-valued scalar \(0\le g\le1\) on a line. To justify
the axis alignment, the rotations tend to the identity and
act continuously on each \(L^1\) test function. Boundedness
of the profiles suffices for convergence against those tests.

The summable energy drops in (OS3) make the consecutive
weak limits equal. Thus the limit satisfies its stationary
winner equation and inherits the floor (TD8) in every fixed
translate. If the set \(0<g<1\) has positive measure,
the threshold equation makes \(T_rg=\theta\) on a set
of positive measure. Analyticity and Mehler injectivity
then give \(g\equiv\theta\). Its priced energy is
\(1/3-\tfrac32(\theta-2/3)^2\), below the escaping floor.
Otherwise \(g\) is ordinary and the preceding comparison
applies. This proves positive separation from the grouped
class even when there is no bound on the number of intervals.

## Scale-linked chains and approximate strips

Let \(B_k(u)\), \(k\ge0\), be a simultaneous local weak-*
limit of the profiles at centers \(r^k q_n\) of one
actual maximizing partition, with \(|q_n|\to\infty\).
The exact limiting winner rule says that \(B_k\) is
supported pointwise on the maximizers of \(T_r B_{k+1}-\beta\).
The profiles are simplex-valued. Assume each of the three
labels is present on a set of positive measure in a chart
\(B_{k_0}\); the three sets may be in different locations.

A supported label \(i\) at a point \(x\) satisfies
\(T_r B_{k+1,i}(x)\ge \theta_i=1/3+\beta_i>0\).
The sum of the three adjusted scores is one, and the
strict positivity of \(\theta_i\) is the price bound for
actual maximizing partitions. Choose \(R>0\) so that a
centered Gaussian of covariance \(\sigma^2 I\) has
probability less than \(\theta_i/2\) outside \(B_R(0)\),
for every \(i\). The score bound implies
\[
       \int_{B_R(rx)} B_{k+1,i}(y)\,dy
                         \ge (2\pi\sigma^2)\theta_i/2 .
\]
The bound follows by removing the conditional Gaussian
tail and bounding the remaining density by
\((2\pi\sigma^2)^{-1}\).
Choose a supported point in this ball at which the winner
rule holds, and iterate. All chosen points remain bounded
since \(|x_{k+1}|\le r|x_k|+R\). Thus every label has a
uniform positive Gaussian mass in all later charts,
using a uniform positive Gaussian density on the balls.
[The limiting winner rule, EI5–EI6](THREE_CELL_EXTERIOR_INDEX_AND_DILATION_CHAIN.md#the-dilation-chain-at-infinity)
[Positive score floor, PP1](THREE_CELL_PRESSURE_CONTRACTION_PROPAGATION.md#a-positive-own-label-score-on-its-winning-set)

Self-adjointness and the maximizing rule at \(B_k\) give
\[
       \mathscr F(B_k)-\mathscr F(B_{k+1})
                      \ge \|B_k-B_{k+1}\|_r^2,\qquad
         \|h\|_r^2=\langle h,T_r h\rangle .                 \tag{OS3}
\]
Indeed the omitted linear term in the expansion is twice
the integrated pointwise score gain. This argument allows
fractional profiles supported on the maximizing scores.
All energies are bounded, so the differences in (OS3)
converge to zero.

For simplex-valued profiles, convergence in the label distance
\(\sum_i\int |B_i-C_i|\,d\gamma_2\) is equivalent to local
\(L^1\) convergence, by Gaussian tail bounds and equivalence
of the Gaussian and Lebesgue densities on compacts. If a
subsequence with \(k\to\infty\) approaches the grouped
strip class in this label distance, choose strips with
errors tending to zero. All three label masses of the
approximate strips are uniformly positive, by the preceding
propagation. Their orientations and closed Gaussian boundary
quantiles range over compact sets, and the label groupings
and their orders have finitely many choices. Along a
subsequence the strips and the profiles \(B_k\) converge
strongly to one limiting grouped profile \(B_*\). Any
vanishing group would force a label mass in that group
to vanish. Thus the only possible degeneration is the
loss of one outer interval from the repeated group,
giving a distinct-group order. If the profile has only
one group it is the constant uniform profile. These
limits all lie in the class excluded above.
Take a simultaneous local weak-* limit of the profiles
\(B_{k+1}\). Compactness of \(T_{\sqrt r}\) on
\(L^2(\gamma_2)\) and (OS3) make its limit equal to \(B_*\),
because the Mehler norm is positive definite.
The adjusted scores converge locally uniformly, so on
every region of strict loss the original winner rule
eliminates that label from the limit. This shows
that \(B_*\) is stationary. The limiting energy retains
the lower bound of (TD8), by the same compactness.
The stationary comparison above is a contradiction.
This proves the asserted eventual separation from strips.

## Exceptional fractional transverse windows

An escaping stationary nonconstant fractional transverse
profile can only mix two equally priced labels \(i,j\)
with probability \(1/2\) each on a winning set \(\Omega\),
and select the remaining label \(k\) outside it.
The grouped comparison excludes such a profile
whenever \(\Omega\) is a single interval, its complement
is a single interval, or \(\Omega\) is a half-line.
All these exclusions hold at every \(0<r<1\).
[Classification of fractional transverse profiles, LT9–LT10](GAUSSIAN_LONGITUDINAL_TAIL_BUDGET.md#fractional-transverse-profiles)

In addition, for \(r\ge339/500\), the mixed set of such an
escaping transverse profile cannot contain intervals of
arbitrarily large length. Translate the transverse profile
by the centers of these intervals. Each fixed translate
is again an escaping window limit of \(A\), with the
same lower bound (TD8). As interval lengths grow these
profiles converge locally to the constant pair mixture.
Its priced energy is \(1/2+\beta_k\), which is at most
\(S_r(A)\) by the quota endpoint bound (PE2) and the
simplex comparison (PE5). This contradicts the energy
floor.
[Quota endpoint bounds and simplex comparison, PE2 and PE5](THREE_CELL_ORDINARY_OUTWARD_LIMIT.md#exclusion-of-fractional-exterior-phases)
