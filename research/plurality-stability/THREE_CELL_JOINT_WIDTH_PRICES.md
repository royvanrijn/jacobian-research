# Joint harmonic optimization and conditional width prices on row 16

The joint [IP5](THREE_CELL_INTERLACED_PROBES.md) tests leave
a positive numerical objective even when signed coefficients of all
degrees through 320 share one cost. A pair model gives a stronger
result. It uses the same width at a radius in the radial term and
in every sine. For eight or twelve equal-mass annuli, this excludes
row 16 for **all** nonconstant balanced step profiles, with arbitrary
real width triples. We give the remaining error for arbitrary
measurable profiles. The unrestricted row remains open.

Use the independently aligned arcs of [SH2](THREE_CELL_SPECTRAL_HEADS.md)
with \(d=.92,\ a=.9025,\ d\nu=e^{-t}dt\), widths \(p(t)\) in the
three-label simplex and \(z=p-\mathbf1/3\), with \(\int z\,d\nu=0\).
Let \(X_d\) denote their gain over the tripod. Use \(U_n,T_n\)
for the two Hermite spectra and \(D=T_1-U_1\). The benchmark is
\[
 J=\sum_{j=1}^{320} b_{16,j} C_j,\qquad
 C_j=\sum_{n=1}^j(U_n-T_n).
\]
The necessary row test is \(J+.00014D>0\) in the SH2 reduction.

For context, [Sharp Hardness for MAX-3-CUT and Quantum MAX-CUT,
§8](sources/heilman-2608.00333v1.pdf#page=22) expands an angular
pairing with opposite arc centers. Here the centers coincide,
so the sine products have no alternating sign. Theorem 1.2 there
covers positive correlations only through \(2/5\).

## All signed combinations with one cost

The [conic experiment](check_three_cell_joint_width_row.py) uses
the last [IP5 numerical model](check_three_cell_disk_row.py)
as its base. Retain the same positive semidefinite radial Gram
and charge its diagonal against the even degrees. With the
notation of [RHT1](THREE_CELL_RADIAL_HEAD_TRANSFER.md), introduce
**one** \(B(t)\) and one signed \(f_m(t)\) per frequency. Require
\[
\begin{split}
 &0\le B\le 2/3,\quad E=\int \min(1,\sqrt t) B\,d\nu,\qquad
 .269\int\sqrt t B\,d\nu\le D,\\
 &|f_m|\le m\pi B/\sqrt6,\qquad
 Y_n\ge \sum_{m+2j=n,\ m>0}
   \left(a^*_{mj}+\int V_{mj} f_m\,d\nu\right)^2 .
\end{split}
\]
RHT1 shows why the cones optimize over arbitrary real combinations
of degrees and harmonics in IP5. No signs of the dual tests are
chosen in advance. A frequency divisible by three can take zero
in the free-error model. For the other frequencies above a cutoff
\(M\), dropping the squares gives an outer model. Taking \(f_m=0\)
instead gives a feasible extension in the scalar model, charging
the entire remaining tripod weight at each degree. These comparisons
bracket the exact optimum **of that discretization** when solved
exactly.

To test local realizability, use a single distribution on sorted
simplex triples at each quadrature node. For each atom form
\[
 B=|z|^2,\qquad
 f_m=\frac{\sqrt{2/3}}{m\pi}
      \left(\sum_i\sin(m\pi p_i)-3\sin(m\pi/3)\right).
\]
Average both with the same probabilities. Retain multiples of
three too. The last run also averages the exact bracket
\(9/4-\sum_i\sin^2(\pi p_i)\) in [CR2](THREE_CELL_CROSS_ROTATION.md)
against this law. This enforces the local trigonometric identities
before mixing. The radial Gram can still have incompatible label
directions across different radii.

| Model through degree 320 | Estimated maximum \(J\) |
| --- | ---: |
| Previous separate tests and IP5 second loss | .01283789 |
| Combined, dropping frequencies above 16 | .01277588 |
| Combined, extending above 16 by tripod means | .01272079 |
| Common triples through frequency 16 | .01265017 |
| Common triples with the CR2 integrand | .01224331 |

The last solution still assigns about .07162 to degree 13,
compared with the tripod's .00414. This is substantial freedom
to redistribute angular energy, as predicted by the explicit
[RHT2 obstruction](THREE_CELL_RADIAL_HEAD_TRANSFER.md). The table gives numerical estimates only. At the specific RHT2
profile, fixing the actual one-point widths makes both pair
marginals point masses. The only possible paired law is their
product, so the third-harmonic redistribution cannot survive with
those fixed widths. This observation does not identify a width
law from just the degree-320 moments.

Use 30 and 90 Gauss–Legendre nodes on \([0,1]\) and \([1,6.6]\)
in \(\sqrt t\), retaining analytic tripod coefficients. The
width mesh has denominator 21. As in DP3, add normalized radial
Gram columns by generalized eigenvalue pricing, now including
the dual charges from the even cones. Stop below pricing violation
\(2\cdot10^{-6}\), rechecking omitted two-index inequalities to
\(10^{-8}\). The solver and quadrature errors are undirected.

## Pair measures and a negative row bound

**JWP1.** Partition the radial line into \(L=8\) or \(12\)
consecutive intervals of equal \(\nu\)-mass. Suppose the widths
are constant on each of them. Write
\(V=\int |z|^2d\nu=L^{-1}\sum_i|z_i|^2\), with \(i\) now indexing
panels. For \(V>0\),
\[
 X_d<-.007V,\qquad J+.00014D<-.09V .                              \tag{1}
\]
There are no restrictions on the annular triples beyond the
simplex and ordinary balance. The maximum row objective here is
zero, attained at equal widths.

The relevant common moments are particularly simple. Select a
uniform label and let \(x_i\) be its centered width on panel \(i\).
The joint law of \(x_i,x_j\) supplies **all** products of scalar
features at those panels. In particular with
\(g_0(x)=x,\ g_m(x)=\sin(m\pi(1/3+x))\), the same pair integral
gives \(x_i x_j\) and \(g_m(x_i)g_m(x_j)\) for every \(m>0\).
For a genuine joint law the matrix of moments of all the \(g_m(x_i)\) is positive
semidefinite. We use marginal consistency and the stronger
conditional balance equations
\[
 \sum_j\mathbb E[\lambda_i(x_i)x_j]=0
\]
for every panel and scalar test, including the self term. This is
the [conditioned pair construction](THREE_CELL_CONDITIONED_PAIR_WIDTHS.md)
applied to one random label of general triples. The proof uses
a dual feasible point. It does not need sufficiency of the
two-panel marginal conditions for a global law.

### The priced kernel

Use the [polar expansion](THREE_CELL_GLOBAL_ANGULAR_COMPATIBILITY.md)
and [DV1](THREE_CELL_EXACT_DIAGONAL_VARIANCE.md). Keep polar
orders \(n\le480\) and angular frequencies \(m\le96\).
These polar orders are separate from the Hermite cutoff in \(J\).
Let \(q_{nm}=2^{-n}\binom n{(n-m)/2}\) on the permitted parity,
zero otherwise, and use the panel masses \(v_{ni}\) of
\(\operatorname{Gamma}(1+n/2,1-d^2)\), with the second parameter
a scale. Define the symmetric, entrywise nonnegative matrices
\[
 K^m_{ij}=\sum_{n=0}^{480}
    b_n (2-1_{m=0})q_{nm}v_{ni}v_{nj}/c_m^2,\qquad
 b_n=(1-d^2)(2d)^n\Gamma(1+n/2)^2/n!,
 \quad c_0=1,\quad c_m=m\pi\ (m>0).
\]
Here \(q_{nm}=0\) also for \(m>n\). Write \(s_m=g_m(0)\),
\(d_m=g'_m(0),\ F_m=g_m-s_m\) and \(R_i^m=\sum_j K^m_{ij}\).
Subtract the linear terms in the gain, which sum to zero over
labels on each panel. For any one label, including unbalanced
roundings, the retained expression after this subtraction is
\[
\begin{split}
 A_i(x)&=\sum_m[K^m_{ii}F_m(x)^2+
         2R_i^m s_m(F_m(x)-d_m x)],\\
 B_{ij}(x,y)&=2\sum_m K^m_{ij} F_m(x)F_m(y),\\
 H(x)&=\sum_i A_i(x_i)+\sum_{i<j}B_{ij}(x_i,x_j).
\end{split}
\]
The full centered expression \(H_\infty\) uses all orders and
frequencies. At frequency zero this subtracts the constant and
linear parts of the width product. Thus \(X_d\) is the sum of
\(H_\infty\) over the three labels.

For \(V_x=L^{-1}\sum_i x_i^2\) the omitted absolute error is
below \(10^{-10} V_x\) when \(V_x>0\). Indeed
\(|F_m|/c_m\le |x|\) and
\(2|s_m(F_m-d_m x)|/c_m^2\le x^2\), so each ordered polar
contribution costs at most twice its mass times \(L V_x\).
Use \(b_n\le(n+1)d^n\) by the initial two values and
\(b_{n+2}/b_n=d^2(n+2)/(n+1)\). The replay sums the binomial mass
of \(|m|>96\) through \(n=480\) against this bound and adds the
full arithmetic-geometric tail. Multiplying by \(2L\le24\)
gives the claimed error.

### Joint dual certificate

Take a scalar grid in \([-1/3,2/3]\) consisting of zero and
177 points on each side, geometrically spaced in magnitude
between \(10^{-7}\) and the respective endpoint. For directed
pairs use prices \(h_{ij}(x)\), and for each panel a signed
balance price \(\lambda_i(x)\), all zero at zero.
The [directed replay](check_three_cell_joint_width_prices.py)
checks, simultaneously on the grid,
\[
\begin{split}
 L B_{ij}(x,y)&\le h_{ij}(x)+h_{ji}(y)
 +\lambda_i(x)y+\lambda_j(y)x+.00002(x^2+y^2),\\
 L A_i(x)+\sum_{j\ne i}h_{ij}(x)-\lambda_i(x)x&\le-.0279x^2,\\
 \lambda_i(y)-\lambda_i(x)&\le1.51(y-x)\qquad(x<y).
\end{split}                                                       \tag{2}
\]
The third line needs only adjacent pairs. The first is checked
for every combination, with the double zero exact. Summing gives
\[
 L H(x)\le-(.0279-.00002(L-1))\sum_i x_i^2+
             \left(\sum_i\lambda_i(x_i)\right)\left(\sum_jx_j\right).
                                                                    \tag{3}
\]
The last product vanishes under balance. It is also what lets
the same test handle unbalanced grid roundings.

The [integer file](three_cell_joint_width_prices.json) stores
\(h_{ij}(x)/x^2\) and \(\lambda_i(x)/x\) on selected knots, scaled
by \(10^{10}\). Use the listed indices on the negative side in
increasing width order and their reflection about index 177 on
the positive side. Interpolate the ratios linearly in \(x\) on
each side separately. Read the pairs \(i<j\) in lexicographic
order, then their reversals in that same order, then the balance
prices. These coefficients were found by linear feasibility on
the normalized constraints, adding violated pair rows. Only the
rounded data and verification enter the result.

### Removing the grid

Round each scalar \(x_i\) independently to adjacent grid entries
\(Y_i\) with mean \(x_i\). For any balanced scalar input the
expectation of the product in (3) is
\(\sum_i\operatorname{Cov}(\lambda_i(Y_i),Y_i)\), at most
\(1.51\sum_i\operatorname{Var}Y_i\) by the slope bound. The
total cost is small relative to the input because on adjacent
same-sign grid points \(u<v\),
\[
 \operatorname{Var}Y_i=(x_i-u)(v-x_i)
 \le x_i^2(v-u)^2/(4uv)\le .002x_i^2 .
\]
On the two intervals meeting zero use \(10^{-14}/4\).

For the cost of rounding in \(H_\infty\), consider the full
pairing of arcs of widths \(p,q\) with angular kernel \(k\)
relative to uniform angular measure at a pair of radii. Its
second derivative in \(p\) is
\([k(\pi(p+q))-k(\pi(p-q))]/2\), by differentiating the
endpoint integral. It is at least \(-k(0)/2\), and the mixed
derivative is nonnegative, being half the sum. Thus the same
estimate works on a self-pair by adding the two pure derivative
bounds. After summing the ordered pairs, the second derivative
in \(x_i\) is at least \(-L^{-1}\) times the average zero-angle
row on panel \(i\). By DV1 that average is at most
\[
 1+2\sqrt\pi\,\frac d{\sqrt{1-d^2}}\sqrt{1+\log L}<16.6
\]
using the conditional mean of \(t\) on the last panel. Linear
subtractions do not affect this calculation. Round one coordinate
at a time to incur at most \(8.3\operatorname{Var}Y_i/L\).
This argument uses the full positive angular kernel.

Apply (3) to the roundings, including the relative tail at \(Y\)
and \(\mathbb E Y_i^2=x_i^2+\operatorname{Var}Y_i\). Summing over
the three labels gives
\[
 X_d\le-(.0279-11\cdot.00002-10^{-10})V+
                10(.002 V+3\cdot10^{-14}/4).
\]
This proves the first inequality of (1) if any component has
magnitude at least .0002, since then \(V\ge .0002^2/12\).

For smaller inputs put
\[
 A=\sum_m d_m^2 K^m-\operatorname{diag}
       \left(\sum_{m>0}(m\pi s_m)^2 R^m\right).
\]
This is the quadratic term of \(H\). Directed positive pivots
on the difference basis \(e_i-e_L\) verify \(LA\prec-.2 I\)
on the balance plane. The replay also bounds
\(L\sum_{m>0}(m\pi)^3 R_i^m<250\).
Taylor's theorem along the segment from zero bounds each sine
product's remainder by
\((m\pi)^3(|x_i|+|x_j|)^3/6\). Use
\((u+v)^3\le4(u^3+v^3)\) for nonnegative \(u,v\) to get total
remainder at most \((4/3)250\cdot.0002 V_x\).
Adding the omitted terms proves the same strict bound.

### Passing to the actual Bernstein row

For step widths \(|C_j|\le10jV\). The radial contribution is
at most \(V\). At each angular frequency \(1\le m\le j\), project
the normalized sine vectors of IP3 onto the radial basis through
degree \(j\). The squared change costs at most \(2V\) by the
Lipschitz bound and orthogonality. For the cross term with the
tripod, the label sum of the change has magnitude at most
\(m\pi |z|^2/\sqrt2\) pointwise by Taylor and the simplex sum.
Pairing with the projected constant function thus costs at most
\(2\||z|^2\|_2\le2\sqrt L V\). This proves the cumulative estimate.

Using the [SH2 series](THREE_CELL_SPECTRAL_HEADS.md#the-remaining-degrees)
at \(d\), the absolute error between \(J\) and \(X_d/(d(1-d))\)
is at most
\[
 10V\left(\frac{d^{320}(321-320d)}{(1-d)^2}
     +\frac{u^{17}(18-17u)}{(1-a)^2(1-u)^2}\right)<10^{-6}V,
 \qquad u=(d-a)/(1-a).
\]
This follows by summing \(j\binom{j-1}k a^{j-1-k}\) for each
omitted binomial order. By the [DP3 Taylor estimate](THREE_CELL_DISK_POLYNOMIAL.md)
and the last panel mean, \(D\le\sqrt{3\pi}\sqrt{1+\log L}\,V/2<3V\).
This completes (1).

## What remains for arbitrary widths

**JWP2.** Let \(\bar p\) be the conditional mean on either panel
system and use \(V=\int|\bar p-\mathbf1/3|^2d\nu\) here. Put
\[
 H(t)=\int_0^t(p-\bar p)\,d\nu,\qquad
 W=\int_0^\infty \|H(y^2)\|_1\,dy .
\]
For arbitrary measurable balanced widths, the row necessarily obeys
\[
 J+.00014D\le
 \frac{-.007V+2.66W}{d(1-d)}+.00014D+
 \frac{2}{3(1-d)}(d^{320}+u^{17}).                                \tag{4}
\]
Indeed use the two smoothed indicators in the proof of
[RHT5](THREE_CELL_RADIAL_HEAD_TRANSFER.md) with reference
\(\bar p\). Each endpoint travels on a fixed ray within a panel,
at speed \(\sqrt2\) in \(y\). Each centered sum of the two
smoothed indicators has derivative at most
\(2d/\sqrt{\pi(1-d^2)}<2.66\) there by Gaussian differentiation.
Integrate against \(p-\bar p\) by parts on each panel. The
primitive vanishes at every boundary, including the limit at
infinity, so changes of ray between panels incur no error.
This gives \(X_d(p)\le X_d(\bar p)+2.66 W\). Apply (1), with
equality of the reference gain to zero when \(V=0\), and use
the general absolute SH2 remainder. In particular (4) excludes
the row whenever its right side is nonpositive. Large residuals
within annuli still have to be handled. The pair laws alone
also need not be the marginals of a single width field.

## Replay

Run from this directory with assertions enabled. The first command
checks the mathematical certificate with python-flint. The second
is a floating optimization with NumPy, SciPy and Clarabel. Tested
with Python 3.12.3, python-flint 0.9.0, NumPy 1.26.4, SciPy 1.14.1
and Clarabel 0.11.1.

~~~sh
python3 check_three_cell_joint_width_prices.py
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 check_three_cell_joint_width_row.py
~~~
