# Positive radial interpolation of joint energy and winner tests

For \(r\in[.892,.920]\) there is one finite family of polar probes
for which the noise-stability deficit of any planar partition
is determined to error less than \(10^{-6}\), and its correlation
derivative to error less than \(10^{-4}\). Restrictions of the
same probes to fixed spatial test sets give integrated score-winner
comparisons with error less than \(10^{-6}\). The assignments are
common to all rates and all comparisons. Any fixed finite family of
additional physical probes can be retained exactly in the moment body.

The construction uses positive, monotone angular kernels on a
quadratic radial grid. It also applies to the independently aligned
relaxation by separate concavity in the arc widths. Whether the
joint tests exclude the uncovered .920 moment regions remains open.

[Exact Fourier moment realization](THREE_CELL_SIMULTANEOUS_FIRST_MOMENT_ENVELOPE.md)
· [Radial Peano bounds](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md)
· [Exact paired arc formula](THREE_CELL_SHARP_ALIGNED_PAIR.md).

## Positive interpolation on the full polar kernel

Write \(d=1-r^2\), \(\kappa=r^2/d\), \(c_r=r/d\) and
\[
 K_r(R,S,z)=d^{-1}
    \exp\big[-\kappa(R^2+S^2)/2+c_rRSz\big],
 \qquad z=\cos(\theta-\varphi).
\]
The two radial measures are \(d\nu(R)=Re^{-R^2/2}\,dR\);
the two angular measures are normalized Haar measure. On each
radial cell of length \(h=1/100\) in \([0,6]\), use the three
nonnegative Bernstein weights \((1-u)^2,2u(1-u),u^2\) in the normalized
cell coordinate \(u\). The coefficient maps take the value at the
left or right endpoint, or take the middle control
\(2f(m)-(f(a)+f(b))/2\) on the cell \([a,b]\), \(m=(a+b)/2\).
Use the tensor product of these coefficient maps on \(K_r\).
Merge the Bernstein weights of adjacent cells at their common
endpoint. Denote the 1,201 nonnegative weights by \(B_j\)
and the two-variable control kernels by \(K_{r,jk}(z)\).
The weights sum to one on \([0,6]\) and are zero outside. This gives
the kernel with zero exterior rows
\[
 K_r^{\rm int}(R,S,z)=\sum_{j,k}B_j(R)B_k(S)K_{r,jk}(z).             \tag{JP1}
\]
Every control kernel is nonnegative and nondecreasing in \(z\).

Apply the same estimates to \(K_r\) and to
\(\partial_z K_r=c_r R S K_r\). In the derivative test a
middle control, after factoring out the midpoint radius in its
variable, has the form \(2K_r(m)-\mathbb E_{\rm end}K_r\).
The expectation puts masses \(a/(2m), b/(2m)\) on the two endpoints
in that variable. Its mean displacement from the midpoint is
\(h^2/(4m)\). The value test uses the two equal masses.
Endpoint controls evaluate the kernel. A zero radius in
an endpoint derivative control gives zero identically.

Uniformly for each fixed value of the other variable at most 6,
write \(L\) for an upper bound on the absolute logarithmic
derivative of \(K_r\) in the cell variable. Its second derivative
in that variable is bounded in absolute value by
\((L^2+\kappa)K_r\). On cells with upper endpoint at most .12,
one can use \(L=37\), so either endpoint expectation differs
from the midpoint value relatively by at most
\(\exp(37h/2)-1<.21\). On all other cells \(m\ge .12\) and \(L=69\)
suffices. Taylor at the midpoint bounds the relative difference by
\[
  \frac{69 h^2}{4m}
    +\frac{(69^2+\kappa)h^2}{8}\exp(69h/2)<.21 .
\]
Thus for each variable separately the middle stencil applied to
the positive underlying kernel is within \(\epsilon=.21\) of
the original midpoint value. For two middle stencils, apply the
positive and negative parts of the first stencil to the bounds for
the second. The result is at least
\([2(1-\epsilon)-(1+\epsilon)^2]K_r(m_1,m_2,z)>0\).
The \(R S\) factors in the derivative test use the two separately
normalized endpoint expectations, so the same proof applies to the
derivative even on the cell meeting the origin.

## Joint finite comparison

Set \(\omega_j=\int B_j\,d\nu\). For any assignment
\(f=(1_{A_1},1_{A_2},1_{A_3})\) write
\[
 w_{ji,m}=\int B_j(R)e^{-im\theta} f_i(R,\theta)\,d\gamma_2
 \qquad (|m|\le180).
\]
Write \(\widehat K_{r,jk}(m)\) for the normalized Haar Fourier
coefficient of \(K_{r,jk}(\cos\theta)\). The finite quadratic
objective is
\[
 {\cal P}_r(w)=\sum_{i,j,k}\sum_{|m|\le180}
                   \widehat K_{r,jk}(m) w_{ji,m}\overline{w_{ki,m}} .
                                                                  \tag{JP2}
\]
Apply the two stencils to
\(d^{-1}e^{-\kappa(R^2+S^2)/2}I_{|m|}(c_rRS)\) to obtain the
coefficients, where \(I_m\) is the modified Bessel function.
For the probes \(w^T\) of the centered simplex,
\[
 \left|S_r(A)-S_r(T)-[{\cal P}_r(w)-{\cal P}_r(w^T)]\right|<10^{-6},
 \quad
 \left|S'_r(A)-S'_r(T)-\partial_r[{\cal P}_r(w)-{\cal P}_r(w^T)]\right|
 <10^{-4}.                                                       \tag{JP3}
\]
The rates vary with the same \(w\). The absolute error for a
single energy has the same bound. These estimates also apply
to the sum of the three aligned-arc energies. For the latter one
can alternatively use a real width comparison. Define \(p_{ji}\)
as the \(B_j\)-weighted average of the width \(p_i(R)\), with
denominator \(\omega_j\). With the entire control kernels, separate
concavity of the individual arc pairings and Jensen bound the
interpolated aligned objective above by the pairings of \(p_j,p_k\),
weighted by \(\omega_j\omega_k\). Indeed the second width derivative
is proportional to the difference of the kernel at the sum and
difference of the widths, and is nonpositive by monotonicity in the
cosine. The total mass equation includes the exterior masses.

For score winners, fix a measurable spatial test set \(C\).
In the bilinear version of (JP2), use the extra probes
\(\int 1_C B_j e^{-im\theta} f_i\,d\gamma_2\) on the first input
and the existing probes of \(f_i-f_\ell\) on the second.
Call the result \({\cal P}_r(1_C f_i,f_i-f_\ell)\).
If the actual winner prices are \(\beta\), then
\[
 {\cal P}_r(1_C f_i,f_i-f_\ell)+10^{-6}
       \ge(\beta_i-\beta_\ell)\int_C f_i\,d\gamma_2 .              \tag{JP4}
\]
Use the actual integrated winner inequality, then the radial
approximation since the product of the scalar tested fields
has absolute value at most one. For the angular Fourier error,
the averaged restricted indicator has \(L^2\) norm at most one,
and so does the averaged signed contrast.

The finite moment body can retain the two physical D900 probes
and any finite \(L^2\) test family for orientation, local moments
and linear balance. Include the constant function. With
\(\Psi\) the resulting real probe vector, the support function
for the three columns of moments is exactly
\[
     \int\max_{i=1,2,3} \xi_i\cdot\Psi(x)\,d\gamma_2(x).          \tag{JP5}
\]
This follows by pointwise priced assignment. The body over
fractional assignments is weakly compact and convex. Every
finite vector in it is realized by an ordinary partition.
Indeed the fractional assignments realizing a prescribed vector
are weakly compact and convex in \(L^2\). At an extreme point,
a positive-measure set on which two labels are bounded away
from zero would admit a nonzero bounded scalar perturbation
annihilating the finitely many probes. Obtain it by taking a
linear combination of the indicators of disjoint positive-measure
subsets, more than the number of constraints. Perturb the two
labels by opposite amounts of this function in both signs and
a sufficiently small magnitude. This contradicts extremality.
Intersecting the body with mass and frame constraints therefore
continues to refer to the same ordinary partition. In particular,
a right-contact competitor must satisfy the value and derivative
tests of (JP3) and any imposed (JP4) constraints on this one
body, together with the original labelled moment constraints.

## Directed error bounds

Use the weighted Peano estimates for the quadratic stencil of the
[radial agreement proof](THREE_CELL_RADIAL_AGREEMENT_ROTATION.md).
The weighted \(L^1\) norm of the one-variable interpolation error
on each cell is at most \(g\) times the weighted \(L^1\) norm of the
third derivative on that cell, with
\[
 g=\frac{3h^3}{128}e^{h^2/2}>\frac{h^3}{48}e^{6h}.
\]
The first bound uses the radial factor on the origin cell.
The second is the bound for any other cell. For the tensor
interpolation the two single errors and their product give the
terms with factors \(2g\) and \(g^2\), respectively.
The absolute angular indicator pairing for a single candidate
lies in \([0,1]\) at any radial pair and angular displacement,
also for the aligned-arc sum by the sum of the widths.
Thus subtracting the simplex costs no factor two in this
interpolation error. The same observation gives the truncation
error \(2e^{-18}\) for the two radial tails in the value test.

Conditional on \(X\) let \(Y=rX+\sqrt d Z\) with standard planar
\(Z\), and use \(Z_1=Z\cdot X/|X|\). Under the joint law, the
radial logarithmic score \(A=\sqrt\kappa Z_1\) and the score \(B\)
for the reverse conditioning have \(N(0,\kappa)\) marginals.
Put \(c=c_r z\), \(H_2(x)=x^2-\kappa\) and \(H_3(x)=x^3-3\kappa x\).
The third radial derivative multiplier is \(H_3(A)\). The mixed
derivative of orders \((3,3)\) has multiplier
\[
 P=H_3(A)H_3(B)+9c H_2(A)H_2(B)+18c^2AB+6c^3 .
\]
The weighted absolute integrals are at most
\(\kappa^{3/2}[8\phi(\sqrt3)+2\phi(0)]\) and
\(6(\kappa+c_r)^3\), respectively, by Gaussian moments and
Cauchy–Schwarz. Here \(\phi\) is the standard normal density.
The interpolation error combines these bounds with \(2g,g^2\).

For the rate derivative, the logarithmic score at fixed \(X,Y\) is
\[
 {\cal L}_r=X\cdot Z/\sqrt d-(r/d)(|Z|^2-2).
\]
Its \(L^2\) norm is \((2/d+4r^2/d^2)^{1/2}<13\).
Differentiate the third radial derivative in standardized
form \(\kappa^{3/2}(Z_1^3-3Z_1)K_r\).
Use \(\partial_r Z_1=-R/\sqrt d+(r/d)Z_1\),
\(\partial_r\log(\kappa^{3/2})=3/(rd)\),
\(\|Z_1^3-3Z_1\|_2=\sqrt6\), \(\|Z_1^2-1\|_2=\sqrt2\), and
\(\|Z_1(Z_1^2-1)\|_2=\sqrt{10}\).
Independence of \(R,Z_1\) and \(\mathbb ER=\sqrt{\pi/2}\) give
the checked upper bound \(2100\) for the absolute integral.
For the mixed derivative use \(\partial_r P+P{\cal L}_r\).
The bounds
\(\|A\|_{12},\|B\|_{12}<7\), \(\|R\|_4,\|S\|_4<2\),
\(\kappa, c_r<6\), \(|\partial_r\kappa|<90\) and
\(1/r+2r/d<14\) give the bound \(4\cdot10^7\).
For example \(\|\partial_r A\|_4\le14\cdot7+6\cdot2\),
from \(\partial_r A=(1/r+2r/d)A-(r/d)R\), and analogously
for \(B\). Bound each term of \(\partial_r P\) by Hölder
using these \(L^4\) bounds, and \(P{\cal L}_r\) using
\(\|P\|_2\|{\cal L}_r\|_2\). On each radial tail bound the
conditional absolute score by \(3R+12\), or by \(3S+12\) in
the reverse direction. Thus the tail cost for the rate
derivative is at most \(2[3(6+1/6)+12]e^{-18}\).

For \(|m|\ge181\), the generating function of \(I_m\) gives
\(I_{|m|}(a)\le\exp[a\cosh(1)-|m|]\). On \(R,S\le6\) the
remaining exponential is bounded by
\(\exp[36(r\cosh(1)-r^2)/d]<e^{135}\).
Each tensor stencil has total variation at most nine.
The Fourier multiplier tail is therefore bounded in absolute
value by \(9e^{-46}/(1-.920^2)\).
Parseval of the angular averages \(w_{ji,m}/\omega_j\) bounds
each node's total squared coefficient mass by one. Cauchy–Schwarz
bounds the cross terms at any two nodes, and \(\sum_j\omega_j\le1\).
The derivative uses \(I_m'=(I_{m-1}+I_{m+1})/2\) and the
derivatives of the radial prefactor, bounded by the scalar
inequalities in the replay. The same Cauchy–Schwarz argument
applies. Allow both Fourier tails when subtracting the simplex.

The directed sums of errors are below \(9.461\cdot10^{-7}\)
and \(9.474\cdot10^{-5}\), respectively. The replay verifies
scalar enclosure constants. Optimizing the joint moment body is
a separate obligation.

[Directed comparison constants](check_three_cell_joint_polar_interpolation.py).

~~~sh
.venv/bin/python -B research/plurality-stability/check_three_cell_joint_polar_interpolation.py
~~~

## A numerical low-positive-ray fibre test

At \(r=.920\), a coarser instance used 257 radial cells, 48 angular
cells and Fourier modes through 30. The two D900 probe vectors were
fixed on the same three-label array at an ordered head approximately
\((.21199234,.10773286;.10084553,.05239765)\), with ordinary masses
\(1/3\). The width law used to initialize the fibre is the trial
outside (AL17) in the
[low-ray comparison](THREE_CELL_D900_ANGULAR_RADIAL_LOCALIZATION_0920.md#numerical-test-outside-the-certified-neighborhood).
At each sweep one linear program maximized the smoothed score subject
to the same balance, two physical probe vectors and pointwise label
sum. There were at most twelve mixed cells at each linear-program
vertex. The three seeds used consecutive, radially twisted, and
reversed arcs. After 25 sweeps the computed gains relative to the
simplex were approximately \(-.0230461,-.0233057,-.0230509\).

This search evaluates common spatial assignments and their score
responses. It provides lower trial values on a coarser
floating-point model. The directed error constants above use a
different grid. The pilot has no global optimization or exclusion
claim for this fibre or its neighboring heads.

[Numerical fibre explorer](explore_three_cell_joint_polar_interpolation.py)
· [Starting radial widths](three_cell_joint_polar_interpolation_pilot.json).

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 .venv/bin/python -B research/plurality-stability/explore_three_cell_joint_polar_interpolation.py
~~~


## An exact angular sampling upper bound

There is a finite alternative to bounding the angular tail in (JP2).
Keep the same radial stencils and use an even integer \(L\ge2\).
For \(a\) modulo \(L\), measure agreement at the exact shift
\(a\cdot 2\pi/L\), averaging over one common uniform initial angle.
More precisely let \(g_{ji}(\theta)=\int B_j(R)f_i(R,\theta)d\nu(R)\).
For each label set
\[
 C^i(a)_{jk}=\int g_{ji}(\theta)g_{ki}(\theta+2\pi a/L)\,d\sigma(\theta),
 \qquad
 D^i_{jk}=w_{ji,0}w_{ki,0}.
\]
Write \(M_m\) for the radial matrix of Fourier coefficients
\(\widehat K_{r,jk}(m)\) and let \(\widehat C^i(b)\) be the discrete
Fourier transform of \(C^i\), with normalization \(1/L\) and
negative sign in the exponent. Set \(s(b)=\min(b,L-b)\).
For \(b=0\) the independent-angle matrix \(D^i\) is retained
separately. A direct upper on the interpolated energy is
\[
 {\cal P}_r^\mathrm{orbit}(C,D)=
 \sum_i\left[
   \operatorname{tr}(M_0 D^i)
  +\operatorname{tr}\big(M_L(\widehat C^i(0)-D^i)\big)
  +\sum_{b=1}^{L-1}\operatorname{tr}\big(M_{s(b)}\widehat C^i(b)\big)
 \right].                                                       \tag{JP6}
\]
It bounds the full angular energy with only the radial interpolation
error in (JP3). Thus there is no additive angular truncation error
in (JP6). Replacing a higher frequency by the lowest one in its
residue class can increase the bound.

For the proof the raw radial Fourier kernels have the expansion
\[
 \frac{e^{-\kappa(R^2+S^2)/2}}{d}I_m(rRS/d)
 = \sum_{n\ge m,\ n\equiv m\ (2)}
       \frac{(r/(2d))^n}{d\,((n-m)/2)!((n+m)/2)!}
          v_n(R)v_n(S),
 \qquad v_n(R)=R^n e^{-\kappa R^2/2}.
\]
For \(l\ge m\) of the same parity the coefficient of every
shared order is no larger for \(l\) than for \(m\), by factorial
log-convexity. Applying the same stencil to both radial variables
preserves this order term by term in the positive Gram matrices.
Thus \(0\preceq M_l\preceq M_m\). Fourier expansion of the
angular agreement yields
\(\widehat C^i(b)=\sum_{m\equiv b\ (L)} \overline{w_{i,m}}w_{i,m}^{\mathsf T}\),
where \(w_{i,m}\) is the column of the node moments from (JP2).
The series converges absolutely by Parseval and Cauchy–Schwarz.
With \(L\) even the angular aliases all have the same parity.
For the nonzero residues use \(M_{s(b)}\) to dominate every
member, and at zero use \(M_L\) to dominate all members except
the constant. This gives (JP6).

The same construction retains the full table of cross-label
agreements, with one common reference angle. Its marginals and
categorical triangle inequalities follow by drawing one label
at each node and angle conditional on the common angle. Add
an independent-angle node copy when testing the continuous
angular mean. In particular exact physical probe equations
are linear in the tables for those independent-angle copies,
by including the positive and negative parts of the probes as
additional radial states of zero kernel weight. In general the
discrete mean \(\widehat C^i(0)\) is different from \(D^i\).
The positive difference is precisely the sum of the nonzero
aliases of zero. Exact head equations using independent angles
cannot be imposed on the discrete mean.
