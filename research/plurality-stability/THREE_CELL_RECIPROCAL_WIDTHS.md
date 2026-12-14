# Reciprocal width costs and a bounded radius comparison

Use the notation of [GPW1](THREE_CELL_GRAM_PRICES.md). In particular
\(y=|x|/\sqrt2,\ d\nu=2y e^{-y^2}dy,\ h=\min(1,y)\).
For a measurable triple of circular fractions \(p\) summing to one
with mean \(b=(1,1,1)/3\), write \(z=p-b,\ E=\int h|z|^2d\nu\).
The gain \(X_r\) compares the sum of the three separately centered
arc stabilities to the regular tripod. The arcs need not tile.

We prove the following computer-assisted bounds for \(E>0\).

| Result | Rates | Conclusion |
| --- | --- | --- |
| RW1 | \([.92,.93]\) | \(X_r<-.001E\) if \(\sqrt E\le .00019\) |
| RW1 | \([.93,.935]\) | \(X_r<-.001E\) if \(\sqrt E\le .00013\) |
| RW2 | \([.92,.928]\) | \(X_r<-.001E\) for every balanced width law |

The positive part of [Heilman, Theorem 1.2](sources/heilman-2608.00333v1.pdf#page=3)
covers equal masses through \(2/5\). For the new band we use planar
reduction as in GPW2. The main difficulty for small energy is that
even a pure label on a thin annulus is allowed. We retain the exact
one-sided width loss and estimate the mean by the **average of its
reciprocal cost**. This leaves just one matrix on radial indices.
A second device confines the curvature estimate to a bounded radius,
with no additive tail error as \(E\) tends to zero.

## Common estimates

Use [BWP1](THREE_CELL_BERNSTEIN_WIDTH_PRICES.md) throughout for the
kernel \(M\), its circular mean \(R\), the loss \(d\) in (2), and
the tilted row \(B\). Set \(a=10^{-6}\), \(T=2.9\) for RW1 and
\(T=3.5\) for RW2. Write \(E_-,E_C,E_J,E_F\) for the energies on
\((0,a), C=[a,T], J=(T,18], F=(18,\infty)\), respectively,
and \(E_+=E_J+E_F\). Set \(Y_D=\int_D y|z|^2d\nu\).
Let \(A=C\cup J\) and \(X^A\) denote the gain after setting \(z=0\)
off \(A\). This auxiliary profile may be unbalanced.

### Truncation and the debit at each knot

For \(.92\le r\le.935\) we have
\[
 X_r\le X_r^A-.2E_--.86E_F+.00031E+.00003E_C+.005E_J.            \tag{1}
\]
To see this, first bound the true gain on pairs outside \(A^2\).
For a low argument use \(\int d(y,v)d\nu(v)\ge .5h(y)\)
by [PMT2 (4)](THREE_CELL_PANEL_MOMENT_TRANSFER.md) and SD2.
With \(g=1-r^2,\ \gamma=r^2/g,\ k=r/g\), complete the square to get
\(R\le g^{-1}e^{2a^2/g-\gamma v^2/2}\) when \(y<a\).
The radial products meeting this tail therefore cost at most
\[
 2g^{-1}e^{2a^2/g}\sqrt{2aE_-}
 \sqrt{(\sqrt{\pi g}+g e^{-1/g})E}
 \le .3E_-+.00031E .
\]
Here the second integral uses \(e^{-\gamma v^2}d\nu(v)/h(v)\),
bounded separately below and above 1.

For \(y\ge2.9,\ v\ge2\), the angular concentration
\(\kappa=2kyv>69\) gives \(d\ge.88R\). In BWP1's estimate use
\(1-\cos\theta\ge.45\theta^2\) up to 1 by Taylor's inequality,
then \(1-\cos\theta\ge.45\) up to \(\pi\).
The first moment integral is at most
\(1/(.9\kappa)+(\pi^2/2)e^{-.45\kappa}<1.12/\kappa\).
Use the same mass lower bound \(1.18/\sqrt\kappa\) as in BWP1.
Projection gives \(R\)-mass above 2 exceeding .99.
For \(y\ge2.9\), \(B(y)=(1+\sigma^2)e^{-\sigma^2 y^2/2}\)
is maximal at the upper rate, since \(\sigma^2=g/(2-g)\).
In particular \(B(18)<.001\). On pairs meeting \(F\) without
a low argument this leaves more than \(.86E_F\) after the tilted
two-square inequality of BWP1. The charge on \(A\) for these pairs
is at most \(.002\) per unit energy above 14 by \(B(14)\).
Below 14 it is less than \(.00001\), since the tilted mean has
length at most \(y\), giving the bound
\(2e^{-4^2/(2\sigma^2)}/a\).

Finally subtract the auxiliary gain on those same omitted pairs.
Only the pure increment on \(A\) remains. By the width derivative
in BWP1, counting both orders, it costs at most the integral of
\(M(1)/2\) over the omitted partner per unit \(|z(y)|^2\).
Below \(a\) this costs less than \(.00001h(y)\) by the low row
bound. Above 18 even the integral without the half is bounded by
\[
 \int_{18}^\infty \frac{2v}g e^{-(v-ry)^2/g}dv
 \le \frac{18}{18-ry}e^{-(18-ry)^2/g}.
\]
It is below .0024 on \(A\) and below \(.00001h(y)\) on \(C\).
These estimates prove (1).

At a knot apply BWP1 (2) to \(X^A\) on all pairs outside \(C^2\).
Drop the nonpositive contributions with zero deviation at both
ends or just a compact deviation and a low partner. The high row
loss on \(J\) uses all partners above 2, including \(F\).
After the tilted estimate, this leaves at least
\[
 \tau E_J,\qquad \tau=.064\ \text{for RW1},\quad .15\ \text{for RW2},
 \qquad .88(.99)-B(T)>\tau .
\]
Charge the compact end by exactly BWP1 (3), which includes all
partners above \(T\). Its subtraction uses \(d\ge.7R\) on
\(y\ge2,v\ge T\). Write \(d_i\) for the maximum debit on panels
incident to control index \(i\).

### Interpolation in radius and correlation

Keep the BWP1 degree nine, Lobatto nodes, Bernstein controls and
angular cutoff 144. The new panel edges are
\[
 a,\ .00005,\ .001,\ .006,\ .02,\ .05,\ .1,\ .18,\ .3,\
 .5,\ .8,\ 1.1,\ 1.4,\ldots,T
\]
with step .3 from .5. The old .92 Gram certificate retains its own
panels. At the equispaced tags the Bernstein average of \(h_i\)
lies between \(.97h\) and \(h\) on all meshes by BWP2, since only
the common panel crossing 1 matters.

The BWP1 kernel error is at most \(\eta\widehat E_C\), with
\(\eta=.001\) through .928 and \(\eta=.002\) through .935.
Use \(\widehat E_C=E_C\) without rounding. In the BWP1 Cauchy
bound take \(T_*=3.5,\ \rho=.8\) and replace \(A(H)\) there by
\[
 4(H/(4\rho))^{10}
 \exp\left(T_*H+H^2/2+\gamma\rho^2+
             \frac{(T_*+H)^2}{4(\gamma-1/2)}\right).
\]
Indeed for absolute real shift \(x\) on the Cauchy circle the
imaginary cost is \(\gamma(\rho^2-x^2)\). The real displacement
is at most \(H+x\). Maximize the resulting concave quadratic
in \(x\). The bound increases in \(\gamma\) on this band by
differentiation. The two-variable extra factor \(e^{2k\rho^2}\),
Fourier remainder and small-radius pure derivative estimates
are exactly those in BWP1. The checker adds mixed and pure errors
on both meshes, retaining the individual \(H\) below radius 1.

For the chord of \(X^A\) over a rate step \(\Delta\) ending at \(r_*\)
use [GPW1](THREE_CELL_GRAM_PRICES.md)'s convex quadratic term and
linear row derivative. Balance is unnecessary since the first
terms cancel at each radius. The expression \(sK_{ss}+3r^2 K_s\)
in GPW1 lies in \([-6.9,10]\). The checker bisects
\((c,s)\in[-1,1]\times[0,4]\) at the two endpoint values of
\(r^2\), using affinity. Above 4 the second term has magnitude
below .001 by \(s(12+4s^2)e^{-s^2}\). The first bracket times
\(e^{-u}\) lies between \(-1.81\) and \(2.64\) by the GPW1 mesh
and decreasing tail bound. For negative \(c\) use \(\Phi\le1/2\).
Thus the half difference costs less than 8.5. The chord error is
at most
\[
 \frac{8.5\Delta^2}{8(.92)(1-r_*^2)^{5/2}}(Y_C+18E_J).
\]
The coefficient is below .0013 for steps .0025 through .935,
.0037 on \([.92,.925]\) and .0015 on \([.925,.928]\).

## RW1. A reciprocal estimate for the mean

Use the unrounded scalar deviation law at each of the 154 indices,
with expectation \(\mathbb E_i\) under \(P_i d\nu/m_i\). Work per label.
Write \(x\) for the deviation, \(\mu_i=\mathbb E_i x\) and
\(t_i=\sqrt{m_i/h_i}\). Use \(F_m,c_m,a_m,K_{ij,m},U_i\)
from BWP1, with \(F_m(0)=c_m\). Define
\[
 D_m(x)=(c_m-F_m(x))/x,\qquad
 L_i(x)=\sum_{m=1}^{144}|D_m(x)|
       \left(\sum_j t_j^2 K_{ij,m}^2\right)^{1/2},
 \qquad Q^0_{ij}=\sum_{m=0}^{144} K_{ij,m}c_m^2 .
\]
The continuous value of \(D_m\) at zero is \((m\pi)^2a_m/2\).
Use the following parameters at knots spaced .0025 apart,
including both endpoints of each interval.

| Interval | \(s_0\) bounding \(\sqrt E\) | \(q\) |
| --- | ---: | ---: |
| \([.92,.93]\) | .00019 | .005 |
| \([.93,.935]\) | .00013 | .012 |

Replacing the mixed \(Q_{ij}\) by \(Q^0_{ij}\) costs at most
\(2s_0\sum_i m_i\mathbb E_i[x^2L_i(x)]\).
Indeed telescope the product of the two \(F_m\)'s using
\(|F_m|,|c_m|\le1\). Each difference contributes \(|xD_m(x)|\)
beside the original \(|x|\). Sum the other argument by
Cauchy–Schwarz using
\(\sum_j m_j h_j\mathbb E_j x^2\le E\).
The remaining mixed form is exactly \(\sum m_i m_j Q^0_{ij}\mu_i\mu_j\).

Put
\[
 A_i(x)=U_i(x)-(2s_0 L_i(x)+q y_i)/h_i.
\]
At every knot the checker proves \(A_i>0\), produces
\(B_i\ge\mathbb E_i[1/A_i(x)]\), and verifies
\[
 \operatorname{diag}(1/B_i)+
 \left[t_i t_j(20-Q^0_{ij})\right]_{ij}\succ0.                     \tag{2}
\]
The 20 here multiplies the all-ones matrix. By weighted
Cauchy–Schwarz, \(\mu_i^2\le B_i\mathbb E_i[x^2 A_i(x)]\).
Test (2) on \((\sqrt{m_i h_i}\mu_i)_i\) and sum over labels.
Since the tags reproduce \(y\), this proves
\[
 X^A_r\le -qY_C+\eta E_C-\tau E_J+
                    20\left|\int_C z\,d\nu\right|^2
\]
at the knots. Global balance bounds the last term by
\(40(2aE_-+e^{-T^2}E_+)\le .001E_-+.009E_+\).
Apply the chord bound and (1). In the compact region
\(.005-.002-.0013-.00003-.00031>0\), and on \(J\)
\(.064-.009-18(.0013)-.005-.00031>0\).
The reserves on the other two regions are larger. This proves RW1.

### Continuous scalar check

On the mesh \(x=j/1200,\ -400\le j\le800\), enclose the chords
of \(D_m\) using
\[
 D_m(x)=m\pi\int_0^1(1-u)\sin(m\pi(1/3+ux))\,du,
 \qquad |D_m''|\le(m\pi)^3/12 .
\]
Debit the chord error \((m\pi)^3/(96\cdot1200^2)\) at both nodes
of every segment, using absolute coefficients for the unary sum
and the triangle inequality for \(L_i\). This gives a positive
piecewise affine lower bound \(\underline A_i\). For any
\(\lambda\ge0\), a valid reciprocal bound is
\[
 B_i=\max_{\text{nodes }x}(1/\underline A_i(x)-\lambda x^2)
      +\lambda\left(\frac{s_0^2}{m_i h_i}+\frac1{4\cdot1200^2}\right).
\]
Indeed the reciprocal of the affine lower bound lies under its
chord, the chord of \(x^2\) costs at most the last mesh allowance,
and \(m_i h_i\mathbb E_i x^2\le s_0^2\). Floating point selects a
nonnegative dyadic slope and a square congruence matrix for (2).
Arb checks the actual bounds and strict positive diagonal dominance
after congruence, which also implies the congruence is invertible.

## RW2. Two Gram prices with asymmetric curvature costs

Suppose \(\sqrt E\ge.00019\). Use GPW1 (3) and its triple test
on \(C\), with \(p_0=.0052\) and the following radius prices.
The two new files use 172 radial indices and 128 magnitudes per
side of zero, with the same endpoints and rounding to integers
as GPW1. The adjacent magnitude ratio is at most 1.10.

| Rate | \(q_0\) | Cost per \(Y_C\) for rounding | Left for curvature |
| ---: | ---: | ---: | ---: |
| .92 | .0107 | .007 | .0037 |
| .925 | .0136 | .0099 | .0037 |
| .928 | .0105 | .0101 | .0004 |

At .92 use the original GPW1 price with \(p_0=.0125,q_0=.00925\),
since \(.0125-3.5(.0107-.00925)>.0052\).
At .925 and .928 the directed triple tests after subtracting
\(q_0 y_i/h_i\) give lower bounds exceeding .00948 and .00614,
respectively. The rounding coefficient \(\sqrt\pi r/\sqrt g\)
is below 4.32 and 4.42, respectively. Multiply by \(.1^2/4.4\)
on nonzero intervals as in GPW1 (2). For all knots the remaining
rounding cost is bounded by
\(4.42\cdot3(4\cdot10^{-6})^2/4<.00147E\).

The common balance prices cost at most
\[
 3\sqrt{3E_C}\left(\sqrt{2aE_-}+e^{-T^2/2}\sqrt{E_+}\right)
 \le .1E_-+.04E_++ .001E_C .
\]
Indeed rounding preserves the mean and the mean absolute deviation
from zero for each signed scalar. Use the original global balance
to control the compact mean. Apply the GPW1 summation of the Gram
inequality to the compact pairing with the debit, then the common
bounds above. At each knot, with \(b_r\) the last column, we get
\[
 X^A_r\le -(.97(.0052)-.001) \widehat E_C-b_rY_C
       -.15E_J+.1E_-+.04E_++ .001E_C+.00147E .
\]
Here \(\widehat E_C\ge E_C\) includes the rounding variances.

For interpolation on the last slab let \(t=(r-.925)/.003\).
The loss on \(Y_C\) is at most \(4(.0015)t(1-t)\), keeping
the exact chord factor. For any nonnegative endpoint reserves
\(a_0,a_1\) the identity
\[
 (1-t)a_0+ta_1-t(1-t)(\sqrt{a_0}+\sqrt{a_1})^2
 =((1-t)\sqrt{a_0}-t\sqrt{a_1})^2
\]
allows the left reserve to pay more.
Here \((\sqrt{.0037}+\sqrt{.0004})^2>4(.0015)\).
On the first slab each knot pays .0037. On both slabs charge
at most \(18(.0037)E_J\) separately. Applying (1) leaves at least
\[
 .97(.0052)-.001-.001-.00003-.00147-.00031>.001
\]
per \(E_C\), with larger reserves on all other regions. The RW1
reserves also exceed .001. Thus the strict bound
\(X_r<-.001E\) holds throughout both RW1 ranges and for **all**
\(E>0\) on \([.92,.928]\).

## RW3. Unrestricted consequence

For \(0<r\le116/125=.928\) the regular simplex cylinder uniquely
maximizes balanced Gaussian three-cell stability in every \(d\ge2\),
up to orthogonal transformations, permutations and null sets.
Indeed [GPW2](THREE_CELL_GRAM_PRICES.md#gpw2-from-the-width-comparison-to-partitions)
covers the lower interval and supplies the reduction and equality
argument. By [Heilman–Tarter, Lemma 2.3 and Theorem 1.9](https://doi.org/10.1017/fms.2021.56)
it suffices to treat a planar maximizer. Circular rearrangement
bounds its gain by \(X_r\). RW2 forces \(E=0\) and first-harmonic
equality forces the sectors to align across almost every pair of
radii. [Isaksson–Mossel, Theorem 1.10](https://arxiv.org/abs/0903.3362)
then gives the balanced low-influence voting bound at each fixed
rate, with arbitrary additive error. The extra RW1 ranges alone
do not establish unrestricted optimality past .928. The
[local rounding argument](THREE_CELL_LOCAL_ROUNDING.md) extends
unrestricted optimality through .93.

## Replay

From this directory with NumPy, python-flint and g++ with OpenMP,
run with assertions enabled

~~~sh
python3 check_three_cell_gram_prices.py 9200
python3 check_three_cell_reciprocal_widths.py
~~~

The second command checks the analytic allowances, eight matrix
tests and both new Gram files. Optional arguments select any of
'small', '9250', '9280'. The files
[9250](three_cell_reciprocal_widths_9250.xz) and
[9280](three_cell_reciprocal_widths_9280.xz) are in the GPW1
little-endian integer format, with the dimensions above.
The [new checker](check_three_cell_reciprocal_widths.py) reuses the
[Bernstein tables](check_three_cell_bernstein_width_prices.py),
[Gram replay](check_three_cell_gram_prices.py) and
[integer loop](check_three_cell_gram_prices.cpp).
The input charge cap increases to 48. The maximum added deficit
corrections were 41 and 12 units of \(2^{-14}\), respectively,
before the five error units. The final cap of 64, feature and
kernel bounds, shifts and integer error proof of GPW1 are unchanged.
The prices are witnesses, so their floating-point optimization
is unnecessary for the proof. These are internal checks. Independent
review and formal verification remain separate.
