# Three balanced Gaussian cells through correlation 23/25

**GPW2.** For every \(d\ge2\) and \(0<r\le23/25\), the regular
three-cell simplex cylinder uniquely maximizes Gaussian noise stability
among measurable partitions into three sets of Gaussian measure \(1/3\).
Uniqueness is up to orthogonal transformations, label permutations and
null sets. The balanced low-influence voting bound follows at each
fixed rate. This is an internal computer-assisted proof.

The new band is \([.9025,.92]\). The main step is a bound on all
measurable circular width profiles on this band. Independent alignment
of each label is allowed, so even the three aligned indicators need
not tile the plane. There is no assumption on first moments, the
number of radial shells, interface geometry or the angular spectrum.
The [earlier lower interval](THREE_CELL_D900_WEIGHTED.md) supplies
\(0<r\le.9025\). For context, the positive part of
[Heilman's Theorem 1.2](sources/heilman-2608.00333v1.pdf#page=3)
applies through \(2/5\).

A pairwise relaxation can prescribe three inconsistent sign
correlations. [BWP3](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#bwp3-an-obstruction-to-carrying-over-the-coarse-margin)
exhibits exactly this problem on a geometric width mesh. Here each
index and width has one three-dimensional vector. Using its inner
products in all the pair inequalities adds a squared norm for
every true profile. The other important choice is to reserve a
cost proportional to radius as well as a cost proportional to
energy. Both rounding and correlation interpolation consume this
radius term. The mesh and the price test differ from the unaugmented
systems in BWP2.

## GPW1. A common width bound

Let \(y\) be the planar Gaussian radius divided by \(\sqrt2\),
\(d\nu=2y e^{-y^2}dy,\ h=\min(1,y)\). Let \(p\) be any measurable
simplex triple with mean \(b=(1,1,1)/3\) and put
\[
 z=p-b,\quad E=\int h|z|^2d\nu,\qquad
 X_r=\sum_\ell\langle f_{p_\ell},P_r f_{p_\ell}\rangle
       -\sum_\ell\langle f_{b_\ell},P_r f_{b_\ell}\rangle .
\]
Here \(P_r\) is Gaussian noise and \(f_{p_\ell}\) is the indicator
of the centered arc of fractional length \(p_\ell(y)\) on each circle.
The reference sum is the tripod stability. For \(E>0\),
\[
\begin{array}{ll}
 X_r<-.0017E & .9025\le r\le .92,\quad E\ge10^{-7},\\
 X_r<-.006E & r=.9025+.0035j,\ 0\le j\le5,\quad E\ge2\cdot10^{-8},\\
 X_r<0 & .9025\le r\le .92 .
\end{array}                                                       \tag{1}
\]
The third line below \(10^{-7}\) follows from
[IB92](THREE_CELL_D900_INNER_0920.md), since the mean circular
mass discrepancy is at most \(\sqrt{3E\int h^{-1}d\nu}/2\le
1.5\sqrt E<.0005\). We prove the first two lines.

### What the six certificates prove

Use the [BWP1 comparison](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#bwp1-a-sufficient-condition-on-measurable-widths)
with its exact panels, angular cutoff 144, debit (3), and 136
nonnegative Bernstein functions \(P_i\) on \(C=[10^{-6},3.5]\).
Write \(E_-,E_C,E_+\) for the energies below, inside and above
this interval and \(Y_C=\int_C y|z|^2d\nu\).
At a control index use its tag \(y_i,\ h_i=h(y_i)\), the mass
\(m_i=\int_C P_i\,d\nu\), and
\[
 s_i=\sqrt{2y_i e^{-y_i^2}/h_i},\qquad A_i=h_i s_i,\qquad
 q_i=m_i/(A_i s_i).
\]
In particular \(\sum_iP_i y_i=y\) and
\(\sum_iP_i h_i\ge.97h\) by the concavity calculation of BWP2.

Use the zero deviation and 149 magnitudes on each side. From
\(4\cdot10^{-6}\) to \(1/3\) on the negative side and \(2/3\)
on the positive side, take equal logarithmic steps and round to
multiples of \(1/(3\cdot10^{12})\). The replay constructs the
integers and checks each endpoint, strict ordering and adjacent
positive magnitude ratio at most 1.085. Only those integers matter.
On \(C\) round each scalar deviation to its adjacent knots with
unchanged mean. Write \(V_\ell\) for the variance and put
\[
 W=\int_C y\sum_\ell V_\ell\,d\nu,\quad
 \widehat E_C=E_C+\int_C h\sum_\ell V_\ell\,d\nu,\quad
 \widehat Y_C=Y_C+W .
\]
For \(0<l\le t\le u\), the ratio \((u-t)(t-l)/t^2\) is at most
\((u-l)^2/(4ul)\). On intervals incident to zero use the squared
mesh width divided by four. Thus
\[
 4.17W\le .007Y_C+\delta,\qquad
 \delta=4.17\cdot3(4\cdot10^{-6})^2/4=5.004\cdot10^{-11},          \tag{2}
\]
since \(\int_C y\,d\nu<1\).

Write \(Q_{ij},U_i\) for the mixed and unary coefficients in
[BWP1](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md#the-common-price).
They include the radial kernel and all retained angular terms in the
same labeling. For each of the six rates in (1), the certificate gives
\(|\lambda_i(x)|\le3,\ g_i(x)\in\mathbb R^3\) and nonnegative
left and right charges such that for every \(i\le j\) and pair
of nonzero deviations \(x,w\) on the mesh, with \(u=A_i x,\ v=A_j w\),
\[
 (2Q_{ij}(x,w)+2g_i(x)\cdot g_j(w)-\lambda_i(x)-\lambda_j(w))
       s_i s_j uv
 \le H^L_{ij}(x)u^2+H^R_{ij}(w)v^2 .                             \tag{3}
\]
Zero cases follow immediately. As in BWP1 put \(H_{ij}=H^L_{ij}\)
for \(i<j\), \(H_{ij}=H^R_{ji}\) for \(i>j\), and average the two
charges on the diagonal. Set
\[
 B_i(x)=U_i(x)-\sum_j q_j H_{ij}(x).
\]
For **each** \((p_0,q_0)\) below the linear interpolant of
\[
    S_i(x)=x^2[B_i(x)-p_0-q_0 y_i/h_i],\qquad S_i(0)=0
\]
sums to a nonnegative value on every real triple of deviations
summing to zero. The test checks two knots and the forced third
argument. These include all vertices of every simplex slice of a
mesh box, on which the sum is affine.

| Use | \(p_0\) | \(q_0\) |
| --- | ---: | ---: |
| Single knot | .0195 | .007 |
| Interpolation across the band | .0125 | .00925 |

To see why (3) suffices, take each rounded label law at index
\(i\) under \(P_i d\nu/m_i\), and take the product law for every
pair, including a self-pair. This is the exact tensor expansion of
the interpolated compact pairing after independent rounding. Divide
(3) by \(2h_i h_j s_i^2s_j^2\) and sum over ordered pairs with
weights \(m_i m_j\). The additional term on the left per label is
\(\|\sum_i m_i\mathbb E[xg_i(x)]\|^2\ge0\), so it may be dropped.
The balance term has exactly the BWP1 bound, using the common
\(\lambda_i\) for every partner, global balance, and the fact
that rounding never crosses zero. The unary and pair charges
combine to give at most \(-.97p_0\widehat E_C-q_0\widehat Y_C\).

Here is the accounting from BWP1.
The low and high tails contribute at most
\(-.2E_--.08E_++ .00086 E\) after putting the compact Schur
debit in \(U_i\). Balance leakage costs at most
\(.1E_-+.04E_++ .001E_C\). Rounding costs at most \(4.17W\)
and the kernel replacement costs at most \(.008\widehat E_C\).
These estimates precede the uniform-grid test in BWP1 and apply
unchanged to the present rounding. Combining them with (2) gives
at each knot
\[
 X_r\le-(.97p_0-.008-.001)E_C-(q_0-.007)Y_C
      -.1E_--.04E_++ .00086E+\delta .                            \tag{4}
\]
For \(E\ge2\cdot10^{-8}\) use \(\delta/E\le.002502\).
The first pair of prices then gives the second line of (1).

### A curvature estimate retaining the cancellation

As in [PMT1](THREE_CELL_PANEL_MOMENT_TRANSFER.md#one-curvature-bound-for-all-triples),
the quadratic term in \(f_p-f_b\) is convex in \(r>0\).
For the linear term use the angular row \(K\) of PMT1, with
\(s=yr/\sqrt{1-r^2},\ c=\cos\theta,\ u=(1-c^2)s^2\) and
\(A=2\sqrt\pi\,c e^{-u}\Phi(\sqrt2 cs)\). Combining the two
derivatives before taking absolute values gives
\[
 \partial_r^2 K=\frac{y}{r(1-r^2)^{5/2}}(sK_{ss}+3r^2 K_s),
\]
\[
 sK_{ss}+3r^2K_s
 =A[4u^2-(6+6r^2)u+3r^2]
 +s e^{-s^2}[2-(4+6r^2)(1-c^2)+4(1-c^2)^2s^2].
\]
The absolute value of the first bracket times \(e^{-u}\) is
at most 2.55. It suffices to check both endpoint rates by
affinity in \(r^2\). The replay uses intervals of length .001
through \(u=8\), then the decreasing majorant
\((4u^2+12u+3)e^{-u}\). The second term has magnitude below
3.05 by bounding its positive and negative parts separately with
\(s e^{-s^2}<.43,\ s^3 e^{-s^2}<.411\).

The pure second width derivative is half a difference of two row
values. Taylor expansion at equal widths cancels the first-order
terms and the factor two in the linear pairing cancels the Taylor
factor \(1/2\). Consequently the chord loss between adjacent knots
is at most
\[
 \frac{.0035^2}{8}\frac{2\sqrt\pi(2.55)+3.05}
                        {.9025(1-.92^2)^{5/2}}\int y|z|^2d\nu
 <.00225(Y_C+E_-+5E_++10^{-10}).
\]
Above 5 use the Gaussian tail from BWP1. With the second pair of
prices in (4), the coefficient of \(Y_C\) pays the full compact
loss. For \(E\ge10^{-7}\) the constant losses divided by \(E\)
are below \(.00051+.00000225\). The remaining compact reserve
is at least
\[
 .97(.0125)-.008-.001-.00086-.00051-.00000225>.0017 ,
\]
and the two tail reserves are larger. This proves (1).

## GPW2. From the width comparison to partitions

For a balanced planar partition, circular rearrangement of the
indicator of each label at every pair of radii bounds its stability
by the aligned sum. Hence (1) leaves only equal widths. For any
positive angular concentration \(\kappa\) subtract
\(\kappa e^{-\kappa}\cos\theta\) from \(e^{\kappa\cos\theta}\).
The remainder is nonnegative and nondecreasing in the cosine, so
rearrangement still applies. Equality therefore forces equality in
the first-harmonic comparisons for almost every pair of positive
radii. The modulus of the first coefficient at width \(1/3\) is
maximized only by an arc, by integrating the cosine in the direction
of the coefficient. Equality in the pair product aligns the centers.
Fubini gives a fixed center for almost every section of each label.
The three arcs must tile, giving the regular tripod.

For the rearrangement and equality argument see also the
[planar comparison](THREE_CELL_COMPLETE_POLAR_BAND_080.md#gaussian-and-voting-consequences).
At fixed \(0<r<1\) maximizers exist, and for three cells in
dimension \(d\ge2\) every maximizer is cylindrical over a plane
up to rotation and null changes by
[Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56).
This proves the assertion in every dimension on the new band.
Joining [WC2](THREE_CELL_D900_WEIGHTED.md) proves the stated
interval. The fixed-rate implication of
[Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362)
gives, for every additive error \(\varepsilon>0\), an influence
threshold below which balanced three-choice rules on uniform
independent votes have stability at most limiting plurality
stability plus \(\varepsilon\).

## GPW3. The degree-320 test and other consequences

For any actual balanced width law with the
[SH2](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees) bound
\(D=T_1-U_1>1.68\cdot10^{-7}\), write
\(J=\sum_{j=1}^{320}b_{16,j}C_j\). The first-square estimate of
[DP3](THREE_CELL_DISK_POLYNOMIAL.md) gives
\(D\le8E+10^{-9}\) without a competition hypothesis. Thus
\(E>2\cdot10^{-8}\) and \(D<9E\). The SH2 absolute truncation
error and (1) give
\[
 J+.00014D\le X_{.92}/(.92\cdot.08)+.00028D<0.
\]
This excludes row 16 itself, even if the partition does not
compete. We make no assertion that each of the other Bernstein
coefficients has negative sign. The comparison between knots
bypasses that question.

Two consequences of GPW2 use earlier compactness results.

* By [CR6](THREE_CELL_CROSS_ROTATION.md) a finite cross-rotation
  level succeeds throughout \([.9025,.92]\) with first-weight
  cutoff \(9/(8\pi)-1.68\cdot10^{-7}\). This does not give a size.
* The [real-power result, Sections 4–5](REAL_POWER_TRIPOD_PHASES.md#consequences-at-a-global-contact)
  gives some \(\epsilon,\delta'>0\) for which the tripod is the
  unique maximizer for \(0<r\le.92+\epsilon,\ |q-2|<\delta'\).
  Apply the compact-band openness at exponent two from the
  uniform small-correlation interval through .92. This is
  qualitative and supplies no explicit additional endpoint.

## Integer certificate and replay

From this directory use Python 3.12 with python-flint 0.9.0,
NumPy 1.26.4 and g++ 13 with OpenMP. Run with assertions enabled.
An optional list of integers \(10000r\) selects individual knots.

~~~sh
OMP_NUM_THREADS=8 python3 check_three_cell_gram_prices.py
~~~

The [Python checker](check_three_cell_gram_prices.py) imports the
[BWP mesh, kernel and allowances](check_three_cell_bernstein_width_prices.py).
It forms the kernel table in Arb from the Bessel recurrence, including
the signed Bernstein transformation. The
[integer loop](check_three_cell_gram_prices.cpp) checks 827,298,064
pairs per knot. The 42,197 vertex tests are applied at **each**
radial index. The displayed lower bounds are rounded down.

| \(r\) and price input | After subtracting \(.007y_i/h_i\) | After subtracting \(.00925y_i/h_i\) |
| --- | ---: | ---: |
| [.9025](three_cell_gram_prices_9025.xz) | .01973 | .01443 |
| [.906](three_cell_gram_prices_9060.xz) | .01973 | .01444 |
| [.9095](three_cell_gram_prices_9095.xz) | .01974 | .01501 |
| [.913](three_cell_gram_prices_9130.xz) | .01974 | .01513 |
| [.9165](three_cell_gram_prices_9165.xz) | .01973 | .01502 |
| [.92](three_cell_gram_prices_9200.xz) | .01977 | .01623 |

These are lower bounds on the sum of the interpolated costs divided
by the sum of interpolated squared deviations, omitting the all-zero
vertex. Each input is an xz-compressed array of signed little-endian
32-bit integers in row order, with 298 columns in increasing deviation
order, omitting zero. The first 136 groups of four rows give
\(\lambda,g_1,g_2,g_3\) at scale \(2^{20}\). The remaining pairs
of rows give initial left and right charges at scale \(2^{14}\)
for \(i\le j\) in lexicographic order. The search used a coarse
radial and width initialization, squared violation minimization,
then repeated projections of the violated pair and triple inequalities
on successively finer meshes. It distributed a pair deficit between
its ends using the radial weights and continued the prices from the
top rate downward. No search tolerance, convergence assumption or
numerical optimum enters the proof.

### Error accounting for (3)

Let \(B=2^{24}\). Every conversion from an Arb ball to an integer
at a given scale is checked to within one unit. In units \(1/B\)
form integers for \(s_i s_j K_{ij,m}\), \(F_m\), \(s_i\),
\(s_i\lambda_i\) and \(s_i g_i\). The sum of absolute scaled kernel
coefficients divided by \(B\) is at most 64. Both exact and rounded
features have magnitude at most 1, using the sine difference quotient.
The bounds on the remaining three types are 2, 6 and 4 per coordinate.

Products of two features are truncated to the same scale before
the harmonic sum. Form the cross coefficient on the left of (3),
including the \(s_i s_j\) factor, at scale \(B^2\), then truncate
to scale \(B\). The total error in that coefficient is at most
\[
 \big[2(145+64\cdot3)+2(6+2)+6(4+4)+1\big]/B < .00005.
\]
Here the 3 accounts for two input errors and one truncation. Both
cross coefficients have magnitude at most 250. Absolute partial
sums at scale \(B^2\) are bounded by \(250B^2<2^{63}\).

The arguments \(u,v\) are rounded at scale \(2^{62}\). Their
integer magnitudes exceed \(2^{24}\) and are below \(2^{62}\).
Divide both by the smallest common power of two putting their
magnitudes below \(2^{37}\), truncating toward zero. For the comparison
normalize by the larger absolute integer before truncation, using
the same normalizer on the exact pair at scale \(2^{62}\) and on
the truncated pair multiplied back by the common power of two.
The latter has maximum magnitude at most one. The coordinates
of the two pairs differ by at most \(e=2^{-24}+2^{-36}\), and
the true pair has norm at least \(1-e\).
The integer inequality after this step uses signed 128-bit
intermediates. The cross product is below \(2^{107}\) in absolute
value and each charge product is smaller, using \(H\le64\).

For every positive integer deficit divide by the sum of the two
integer squares, converting up to units \(2^{-14}\). Give each
side the maximum required correction over its partners' states.
The largest correction is one unit. This proves the rounded
inequality simultaneously. Add five further units on each side.
Indeed
\[
 .00005+(250+2\cdot64)(2e+e^2)<5\cdot 2^{-14}(1-e)^2 .
\]
This proves (3) on the true data. The signed Gram correction is
evaluated as the inner product of the specified vectors, with
all rounding covered by these bounds.

### Error accounting for the triple test

Round \(q_j\) upwards at scale \(2^{36}\) and \(U_i\) downwards
at scale \(2^{24}\). Use double weights off the diagonal and
one copy per side on the diagonal, giving total charges at scale
\(2^{51}\). The sum of the upper \(q_j\) is below four, so these
totals are below \(256\cdot2^{51}\). Round the charges and the
radius debit up to scale \(2^{24}\) before subtraction.

At a vertex \(x,y,w=-x-y\) with \(l\le w\le u\) adjacent knots,
use weights proportional to
\[
 x^2(u-l),\quad y^2(u-l),\quad l^2(u-w),\quad u^2(w-l).
\]
These integers after clearing the common denominator are formed
with unbounded precision. Normalize to sum one and round each down
at scale \(2^{28}\). The residuals have magnitude below 512, so
subtract \(4\cdot512/2^{28}\) for the weight errors regardless
of sign. The sum of absolute products is below \(512\cdot2^{52}\)
in integer units. All reserve comparisons use integers.

The replays are internal checks of the computer-assisted argument.
Independent review and formal verification are separate obligations.
[RW1–RW3](THREE_CELL_RECIPROCAL_WIDTHS.md) extend the unrestricted
interval to .928. See the [current coverage](THREE_CELL_COVERAGE.md#unrestricted-intervals)
for the remaining gap.
